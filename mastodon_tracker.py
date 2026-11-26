#@ Context context
#@ String paramsJsonPath
#
# ============================================================================
# mastodon_tracker.py
#
# ONE incremental Mastodon tracking pass on a BigStitcher-style BDV/SpimData
# XML (format="bdv.multimg.zarr", as written by omezarr_converter.py
# -- also works on plain bdv.hdf5/bdv.n5 XMLs). Meant to be invoked by
# Convertodon_gui.py once after every conversion pass -- for a
# live-append Luxendo dataset that's still being acquired, that means once
# per watch-folder scan, so it naturally follows whatever "Check for new
# files every ..." interval is already set on the Watch Folder tab. There is
# no loop/sleep in this script itself; it looks at the XML once, does
# whatever incremental work is due, and exits.
#
# On each run it:
#   1. Opens the matching .mastodon project (same stem as the XML), or
#      creates a fresh one if it doesn't exist yet, or if the existing one
#      is clearly linked to a *different* dataset XML (detected by peeking
#      inside the .mastodon zip's project.xml) -- in which case it's
#      considered unusable and a brand new project takes its place.
#   2. Parses the XML properly (not just a quick regex on <last>) to work
#      out how many *leading* timepoints are fully written for every
#      ViewSetup -- i.e. don't appear in <MissingViews> at all. This matters
#      because omezarr_converter.py's <Timepoints><last> is the
#      *total declared* timepoint count (which itself grows as the Luxendo
#      acquisition writes more), not "how many are done" -- completeness is
#      instead expressed per-timepoint via <MissingViews>.
#   3. If that "complete" count is beyond what was tracked last time (kept
#      in a small JSON sidecar next to the .mastodon file), runs the
#      Advanced DoG detector + LAP Linker on just the new timepoints,
#      bridging back to the previously-last-tracked timepoint so tracks
#      continue instead of restarting.
#   4. Saves the project, appends the newly-tracked spots to a CSV, and logs
#      how many timepoints have been tracked in total.
#
# WHY A JSON SIDECAR INSTEAD OF SEVERAL "#@" PARAMETERS
# ----------------------------------------------------------------------------
# This used to take xmlPath/diameterUm/qualityThreshold/etc. directly as
# separate "#@" script parameters, passed on the command line as
# "key1=value1,key2=value2,...". In practice, on at least one real Windows
# + Fiji setup, that comma-separated multi-parameter form reliably triggered
# "[WARNING] Unmatched input: <name>" for every parameter after the first,
# regardless of single- vs double-quoting -- something specific to that
# SciJava/ANTLR argument grammar and outside what's reasonable to keep
# guessing at blind. A single file-path argument (no commas, no embedded
# quotes to get wrong) sidesteps that parser entirely, so all the actual
# settings now travel via a small JSON file instead:
#
#   ImageJ-win64.exe --ij2 --console --run ^
#       "C:/path/to/mastodon_tracker.py" ^
#       "paramsJsonPath='C:/data/out/Pos1_Ch638/Pos1_Ch638_tracking_params.json'"
#
# Deliberately no --headless: Mastodon's own Mamut.newProject()/Mamut.open()
# unconditionally construct a WindowManager -> PreferencesDialog (a Swing
# JDialog), and merely constructing an AWT Frame/Dialog -- even one that's
# never shown -- throws java.awt.HeadlessException when the JVM has
# java.awt.headless=true (which is exactly what --headless sets). Running
# without --headless on a normal logged-in desktop session works fine: the
# dialog gets constructed against the real (if unused) display, nothing
# ever calls .setVisible() on it, and this script still exits on its own at
# the end via System.exit(0) below, so nothing lingers or blocks.
#
# Convertodon_gui.py writes that JSON file for you every time (see
# _track_with_mastodon() -- it lands right next to the XML, as
# <stem>_tracking_params.json, so it's easy to inspect if something looks
# wrong). The JSON keys are: xmlPath (required), and optionally
# mastodonPath, csvPath, logPath, detectorType, diameterUm, qualityThreshold,
# setupId, detectType, addBehavior, starDistModelType, starDistProbThreshold,
# starDistNmsThreshold, starDistEstimatedDiameterXY,
# starDistEstimatedDiameterZ, linkingMaxDistanceUm, allowGapClosing,
# gapClosingMaxDistanceUm, maxFrameGap, allowTrackSplitting,
# splittingMaxDistanceUm, allowTrackMerging, mergingMaxDistanceUm,
# computeFeaturesEachUpdate, closeOnFinish, writeCsv, writeLog,
# interpolateMissingSpots, forceRetrack, regenerateCsvOnly -- same
# names, same meaning as the old script parameters had (detectorType and the
# starDist* keys are new -- see the detector section of this note, just
# below). Only the
# .mastodon project (and its small .track_state.json progress sidecar,
# which isn't really a "result" -- just bookkeeping) are ever written
# unconditionally; the CSV export and the <stem>_tracking.log are each
# opt-in via writeCsv/writeLog (both default False if omitted).
#
# ----------------------------------------------------------------------------
# NOTE ON THE MASTODON SCRIPTING API
# ----------------------------------------------------------------------------
# Detector/linker setting keys (RADIUS, THRESHOLD, ADD_BEHAVIOR, SETUP,
# MIN_TIMEPOINT, MAX_TIMEPOINT for "Advanced DoG detector"; and
# LINKING_MAX_DISTANCE, ALLOW_GAP_CLOSING, GAP_CLOSING_MAX_DISTANCE,
# MAX_FRAME_GAP, ALLOW_TRACK_SPLITTING, SPLITTING_MAX_DISTANCE,
# ALLOW_TRACK_MERGING, MERGING_MAX_DISTANCE, MIN_TIMEPOINT, MAX_TIMEPOINT for
# "LAP Linker") follow the official Mastodon scripting tutorial
# (https://mastodon.readthedocs.io/en/latest/docs/partA/scripting_mastodon.html)
# and the standard TrackMate LAP-tracker keys Mastodon's tracking backend
# reuses. DETECTION_TYPE's exact enum string ("brighter"/"darker" here) was
# NOT confirmed against the docs -- if it's wrong for your Mastodon version,
# it will just log a warning and fall back to the detector's default rather
# than crash. If anything else here mismatches your installed version, run
# trackmate.infoDetectors() / trackmate.infoLinkers() once in the Script
# Editor (two lines are already there, commented out, below) to print the
# exact keys it expects.
#
# THE "StarDist detector" (detectorType="stardist")
# ----------------------------------------------------------------------------
# Mastodon's readthedocs page for this detector
# (https://mastodon.readthedocs.io/en/latest/docs/partC/deep_lineage/detectors.html)
# documents the GUI dialog only -- it does not list the scripting key names,
# unlike the built-in "Advanced DoG detector"/"LAP Linker" covered by the
# scripting tutorial above. The detector name string ("StarDist detector")
# and setting keys used below were instead confirmed directly against the
# mastodon-deep-lineage plugin source
# (https://github.com/mastodon-sc/mastodon-deep-lineage, tag
# mastodon-deep-lineage-0.5.3): the @Plugin(name=...) annotation on
# StarDistDetector.java gives the detector name, and the KEY_* constants in
# StarDistDetectorDescriptor.java give the setting keys
# (starDistModelType/starDistProbThreshold/starDistNmsThreshold/
# starDistEstimatedDiameterXY/starDistEstimatedDiameterZ/
# starDistExpectedDiameterXY/starDistExpectedDiameterZ). It still shares the
# base SETUP/MIN_TIMEPOINT/MAX_TIMEPOINT keys with every other detector (see
# DeepLearningDetector.java, the common superclass of StarDist/Cellpose3/
# Cellpose4). starDistModelType is set from the Java enum
# org.mastodon.mamut.detection.stardist.StarDist.ModelType by its enum
# constant name (DEMO, PLANT_NUCLEI_3D, FLUO_2D, CHO_CELLS_2D,
# NUCLEI_BOUNDARY_2D, SOSPIM_3D, CONFOCAL_3D, SPINNING_DISK_3D) -- NOT its
# display name ("Default Model", "Plant Nuclei (3D)", ...) as shown in the
# GUI dropdown; starDistExpectedDiameterXY/Z are derived from that model's
# own built-in expected diameter (mirroring what the GUI's own
# persistSettings() does) rather than taken from the JSON, since they
# describe the chosen model, not something the operator tunes.
#
# Unlike "Advanced DoG detector", StarDist is implemented in Python and run
# via the Appose Java<->Python bridge (see
# Plugins > Tracking > Python Environments for Detection/Linking in Fiji):
# the FIRST run needs an internet connection and downloads ~5.5GB for the
# Python environment + model, and it is far slower without a GPU (mastodon-
# deep-lineage's own docs recommend a GPU, ideally NVIDIA, for every
# detector/linker it adds). None of that is specific to this script --
# it's how Mastodon itself runs the StarDist detector -- but it means a
# first stardist pass through this script can take a lot longer than usual,
# and should ideally be tried once interactively in Mastodon's own GUI
# first, so the environment installs when you can see what's happening.
# ============================================================================

from org.mastodon.mamut import Mamut
import os
import time
import json
import csv
import zipfile
import xml.etree.ElementTree as ET
import java.lang.System as JSystem

# Retried rather than a single open(): this file is written by the GUI
# process and this script launched right after, pointing at it -- when
# several files are converting/tracking at once (or on a network drive),
# there can be a brief window where this freshly-spawned process doesn't
# see it yet, even though it was already written and closed before this
# process was even started. Without this, that race alone would fail the
# whole tracking pass for whichever file happened to hit it, with nothing
# to retry from (the GUI side has no way to tell this apart from the file
# genuinely not existing).
_params_err = None
for _attempt in range(3):
    try:
        with open(paramsJsonPath, "r") as _pf:
            _p = json.load(_pf)
        break
    except Exception as _e:
        _params_err = _e
        if _attempt < 2:
            time.sleep(2)
else:
    raise IOError("Could not read paramsJsonPath '%s' after 3 attempts, 2s apart (last error: "
                  "%s)." % (paramsJsonPath, _params_err))

xmlPath = _p["xmlPath"]
mastodonPath = _p.get("mastodonPath") or None
csvPath = _p.get("csvPath") or None
logPath = _p.get("logPath") or None
diameterUm = float(_p.get("diameterUm", 10.0))
qualityThreshold = float(_p.get("qualityThreshold", 1000.0))
setupId = int(_p.get("setupId", 0))
detectType = _p.get("detectType", "brighter")
addBehavior = _p.get("addBehavior", "ADD")
# Which detector to run: "dog" (default -- Mastodon's built-in "Advanced DoG
# detector", the only one this script supported before) or "stardist" (the
# mastodon-deep-lineage "StarDist detector" -- see the NOTE ON THE MASTODON
# SCRIPTING API section above for how its keys were confirmed and what a
# first run costs). Unknown values fall back to "dog" with a warning, logged
# from run_tracking_increment() once trackmate/logger are available.
detectorType = _p.get("detectorType", "dog")
# Only meaningful when detectorType == "stardist"; ignored (and not even
# read) otherwise, same as diameterUm/qualityThreshold/detectType/
# addBehavior are ignored when detectorType == "dog". Defaults mirror
# StarDist.ModelType.DEMO's own defaults (DEFAULT_PROB_THRESHOLD/
# DEFAULT_NMS_THRESHOLD/DEFAULT_ESTIMATED_DIAMETER_XY/_Z in StarDist.java).
starDistModelType = _p.get("starDistModelType", "DEMO")
starDistProbThreshold = float(_p.get("starDistProbThreshold", 0.5))
starDistNmsThreshold = float(_p.get("starDistNmsThreshold", 0.4))
starDistEstimatedDiameterXY = float(_p.get("starDistEstimatedDiameterXY", 30.0))
# -1 (StarDist's own "don't know" sentinel -- see estimatedDiameterZ in
# StarDistDetector.java) rather than a positive default: unlike diameterXY,
# a positive default here would silently apply to 2D data too, where a Z
# diameter is meaningless.
starDistEstimatedDiameterZ = float(_p.get("starDistEstimatedDiameterZ", -1.0))
linkingMaxDistanceUm = float(_p.get("linkingMaxDistanceUm", 15.0))
allowGapClosing = bool(_p.get("allowGapClosing", True))
gapClosingMaxDistanceUm = float(_p.get("gapClosingMaxDistanceUm", 15.0))
maxFrameGap = int(_p.get("maxFrameGap", 2))
allowTrackSplitting = bool(_p.get("allowTrackSplitting", False))
splittingMaxDistanceUm = float(_p.get("splittingMaxDistanceUm", 15.0))
allowTrackMerging = bool(_p.get("allowTrackMerging", False))
mergingMaxDistanceUm = float(_p.get("mergingMaxDistanceUm", 15.0))
computeFeaturesEachUpdate = bool(_p.get("computeFeaturesEachUpdate", True))
closeOnFinish = bool(_p.get("closeOnFinish", True))
writeCsv = bool(_p.get("writeCsv", False))
writeLog = bool(_p.get("writeLog", False))
# Fills in gap-closing gaps in the exported CSV by linear position
# interpolation -- see append_interpolated_csv_rows for the full
# rationale (mirrors Fiji's own "Interpolate missing spots" command,
# reimplemented directly against the CSV rather than by invoking that
# third-party plugin command). Off by default -- existing behavior
# unchanged unless explicitly turned on. Only meaningful when writeCsv
# is also on; there's nothing for it to write into otherwise.
interpolateMissingSpots = bool(_p.get("interpolateMissingSpots", False))
# Discards any existing .mastodon project/tracking state for this dataset
# before doing anything else, so detection+linking redoes EVERY currently-
# complete timepoint from scratch, as if this were a brand new project --
# see the deletion right after xmlPath is resolved below. Off by default;
# this is destructive (any manual correction made in Mastodon's own GUI is
# lost along with everything else), so it's only meant to be turned on
# deliberately for a one-off full redo (e.g. after changing detector/
# linker settings), not left on.
forceRetrack = bool(_p.get("forceRetrack", False))
# Skips detection/linking ENTIRELY -- just opens the existing .mastodon
# project (must already exist and match this dataset; nothing to
# regenerate from otherwise) and rewrites the CSV fresh from whatever's
# currently in it, honoring computeFeaturesEachUpdate/interpolateMissingSpots
# exactly like a normal pass would. This is the explicit "Regenerate CSV"
# button's mode -- see main() below for where it short-circuits everything
# else. Distinct from the automatic mtime-based regenerate a normal
# "nothing new to track" pass already does on its own (see main()): this
# is for deliberately triggering it on demand, e.g. right after finishing
# a manual correction in Mastodon's own GUI, without waiting for/relying
# on that heuristic.
regenerateCsvOnly = bool(_p.get("regenerateCsvOnly", False))

spot_keys = ['Spot center intensity', 'Spot intensity', 'Spot quick mean',
             'Spot track ID', 'Track N spots', 'Spot ellipsoid aspect ratios',
             'Spot ellipsoid properties']


def log(logger, path_fh, msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    try:
        logger.info(line + "\n")
    except Exception:
        print(line)
    if path_fh:
        path_fh.write(line + "\n")
        path_fh.flush()


# ----------------------------------------------------------------------------
# Which timepoints (0..total_declared-1) are fully written -- present for
# every ViewSetup declared in the XML, i.e. absent from <MissingViews>?
# Works for bdv.multimg.zarr, bdv.hdf5 and bdv.n5 alike, since <Timepoints>/
# <MissingViews> are part of the SpimData schema itself, independent of the
# ImageLoader format. Returns (None, None) if the XML can't be read/parsed
# yet (mid-write).
#
# Deliberately does NOT stop at the first incomplete timepoint -- earlier
# versions of this script (and, symmetrically, of the converter that writes
# this XML) treated a single missing timepoint as "stop here, nothing after
# this ever counts", which meant one corrupted/dropped acquisition
# timepoint would permanently stall tracking even after the converter had
# gone on to successfully write many further timepoints past it. The
# converter now records a confirmed-missing timepoint (a later marker
# proves it isn't just still in progress -- see
# _numbered_nd2_available_timepoints in the converter) as a normal missing
# view and keeps going; this function mirrors that by returning the full
# completeness picture, and it's main()'s job (see plan_tracking_runs)
# to turn that into one or more tracking passes, skipping over any
# confirmed gap instead of stopping at it.
# ----------------------------------------------------------------------------
def read_timepoint_completeness(path):
    try:
        tree = ET.parse(path)
    except Exception:
        return None, None
    root = tree.getroot()
    seq = root.find("SequenceDescription")
    if seq is None:
        return None, None

    tp_el = seq.find("Timepoints/last")
    if tp_el is None or tp_el.text is None:
        return None, None
    try:
        total_declared = int(tp_el.text.strip()) + 1
    except ValueError:
        return None, None

    missing_timepoints = set()
    missing_el = seq.find("MissingViews")
    if missing_el is not None:
        for mv in missing_el.findall("MissingView"):
            t = mv.get("timepoint")
            if t is not None:
                try:
                    missing_timepoints.add(int(t))
                except ValueError:
                    pass

    complete = set(t for t in range(total_declared) if t not in missing_timepoints)
    return total_declared, complete


# ----------------------------------------------------------------------------
# Every ViewSetup id declared in the dataset XML -- i.e. the valid range for
# "Channel to track" (setupId) on the Mastodon tab. Used by main() to catch
# a stale/wrong setupId (most often left over from an earlier, different --
# e.g. multi-channel -- dataset that had it, via the detector's "Remember")
# BEFORE it ever reaches Mastodon's own detector code, where it instead
# surfaces as a bare "IndexOutOfBoundsException: Index: N, Size: M" with no
# indication of what's actually wrong. Returns None (not an empty set) if
# the XML can't be read/parsed yet, same convention as
# read_timepoint_completeness, so a caller can tell "couldn't check" apart
# from "checked, and there are genuinely zero setups" (which shouldn't
# happen, but isn't this function's job to judge).
# ----------------------------------------------------------------------------
def read_declared_setup_ids(path):
    try:
        tree = ET.parse(path)
    except Exception:
        return None
    root = tree.getroot()
    seq = root.find("SequenceDescription")
    if seq is None:
        return None
    setups_el = seq.find("ViewSetups")
    if setups_el is None:
        return None
    ids = set()
    for vs in setups_el.findall("ViewSetup"):
        id_el = vs.find("id")
        if id_el is not None and id_el.text is not None:
            try:
                ids.add(int(id_el.text.strip()))
            except ValueError:
                pass
    return ids


# ----------------------------------------------------------------------------
# Turn "which timepoints are complete" + "what's already been tracked" into
# one or more (detect_from, detect_to, link_from, link_to) tracking passes.
#
# New complete timepoints (beyond last_tracked) are grouped into contiguous
# runs -- a confirmed-missing timepoint splits a run in two, since Mastodon
# has no spot data to link across a timepoint that was never written; a run
# that picks up immediately after last_tracked (no gap in between) still
# bridges from last_tracked exactly as before, but a run that starts after
# a gap has nothing valid to bridge from, so it starts its own fresh track
# at its own first timepoint instead.
# ----------------------------------------------------------------------------
def plan_tracking_runs(complete_timepoints, last_tracked):
    new_ts = sorted(t for t in complete_timepoints if t > last_tracked)
    if not new_ts:
        return []
    runs = []
    run_start = prev = new_ts[0]
    for t in new_ts[1:]:
        if t == prev + 1:
            prev = t
        else:
            runs.append((run_start, prev))
            run_start = prev = t
    runs.append((run_start, prev))

    plans = []
    prev_tracked = last_tracked
    for seg_start, seg_end in runs:
        link_from = max(0, prev_tracked) if seg_start == prev_tracked + 1 else seg_start
        plans.append({"detect_from": seg_start, "detect_to": seg_end,
                      "link_from": link_from, "link_to": seg_end})
        prev_tracked = seg_end
    return plans


# ----------------------------------------------------------------------------
# Best-effort check that an existing .mastodon file is linked to the same
# dataset XML we are about to track (a .mastodon file is a zip archive
# containing a project.xml with the path to the SpimData XML it points to).
# ----------------------------------------------------------------------------
def mastodon_project_matches_dataset(mastodon_path, xml_path):
    if not os.path.isfile(mastodon_path):
        return False
    xml_name = os.path.basename(xml_path)
    try:
        zf = zipfile.ZipFile(mastodon_path, "r")
        try:
            names = [n for n in zf.namelist() if n.lower().endswith("project.xml")]
            if not names:
                return False
            content = zf.read(names[0]).decode("utf-8", "ignore")
            return xml_name in content
        finally:
            zf.close()
    except Exception:
        return False


def load_state(state_path):
    if os.path.isfile(state_path):
        try:
            with open(state_path, "r") as f:
                return json.load(f)
        except Exception:
            pass
    return {"lastTrackedTimepoint": -1}


def save_state(state_path, state):
    with open(state_path, "w") as f:
        json.dump(state, f)


def feature_columns(model):
    fm = model.getFeatureModel()
    columns = []
    for spec in fm.getFeatureSpecs():
        try:
            if spec.getTargetClass().getSimpleName() != "Spot":
                continue
        except Exception:
            continue
        feat = fm.getFeature(spec)
        for proj in feat.projections():
            try:
                pk = proj.getKey().toString()
            except Exception:
                pk = str(proj.getKey())
            columns.append(("%s - %s" % (spec.getKey(), pk), proj))
    return columns


def resolve_stable_feature_columns(csv_path, model, logger=None, log_fh=None):
    """Returns the feature (name, projection) column list to use for
    THIS CSV file -- kept stable across every append for the file's
    whole lifetime, even across separate tracking passes/process
    launches.

    feature_columns(model) is NOT safe to use directly on every call:
    Mastodon's FeatureModel only registers a feature's spec once it has
    actually been COMPUTED at least once, and that happens progressively
    as tracking proceeds -- so the very first spots written to a brand
    new CSV (e.g. frame 0, written the moment its own plan finishes,
    before feature computation has caught up any further) can see FEWER
    registered feature columns than spots written moments later in the
    very same pass (once more features have been computed by then), let
    alone a later, separate pass. Since the CSV header is only ever
    written once (when the file is created), calling feature_columns()
    fresh on every append and trusting it to always agree with that
    original header silently corrupts the file the moment the column
    count changes: every column after Z shifts by however many columns
    differ, for every row from that point on -- exactly what broke a
    downstream MATLAB MSD-plotting script that reads this CSV (it showed
    up as the "Spot N links" values suddenly containing detection-quality
    numbers, and the shift cascading into "Spot track ID" from that row
    onward).

    If csv_path doesn't exist yet, this is just feature_columns(model)
    as-is -- about to become the header for the first time, nothing to
    reconcile against. If it does, the EXISTING header's own feature-
    column NAMES (the portion between "Z" and "Interpolated") are read
    back and used as the authoritative list from then on -- looked up by
    name against the model's current feature_columns() so already-
    computed values still get written wherever available, but a feature
    that's newly available now and wasn't part of the original header is
    deliberately left OUT (adding a column to an already-established CSV
    can't be done safely without rewriting every row already in it)
    rather than silently shifting every column after it. Logs this once
    per pass if it actually happens, so it's visible rather than a
    silent gap. A name from the original header no longer produced by
    feature_columns() (shouldn't normally happen -- Mastodon doesn't
    un-register a feature) gets a None projection, written as a blank
    value for every row instead of breaking column alignment."""
    fresh = feature_columns(model)
    if not os.path.isfile(csv_path):
        return fresh
    with open(csv_path, "r") as f:
        header_line = f.readline().rstrip("\r\n")
    header_cols = header_line.split(",") if header_line else []
    # header = ID,Label,Frame,TrackID,X,Y,Z, <feature names...>, Interpolated
    if len(header_cols) < 8 or header_cols[-1] != "Interpolated":
        # Doesn't look like a header this version of the script wrote (a
        # very old CSV predating the "Interpolated" column, or something
        # unexpected) -- nothing reliable to reconcile against, so fall
        # back to whatever's available right now. append_csv_rows only
        # ever writes a header on a genuinely new file, so this doesn't
        # retroactively change what's already on disk.
        return fresh
    existing_names = header_cols[7:-1]
    fresh_by_name = dict(fresh)
    dropped = [name for name in fresh_by_name if name not in existing_names]
    if dropped:
        log(logger, log_fh, "Note: %d feature column(s) are available now but weren't part of "
            "%s's original header (%s) -- left out of this file to keep its column count/order "
            "stable; delete the CSV and re-track to pick them up from a clean file." %
            (len(dropped), os.path.basename(csv_path), ", ".join(sorted(dropped))))
    return [(name, fresh_by_name.get(name)) for name in existing_names]


def _compute_track_ids(model, logger, log_fh):
    """Mastodon's own Model has no getTrackModel() -- that turned out to be
    TrackMate's API (a related but different project/data model), not
    Mastodon's; Mastodon's Model is graph-based (ModelGraph) with no
    single-call track lookup. So this computes track membership directly:
    a plain connected-components pass over the spot/link graph using only
    Spot.edges() (== incomingEdges() union outgoingEdges()) and each
    edge's getSource()/getTarget() -- real, documented Mastodon API
    (https://mastodon.readthedocs.io/en/latest/docs/partD/
    mastodon_data_structures.html). Every spot reachable from another via
    any chain of links gets the same integer ID; these IDs are arbitrary
    and only stable within this one process run -- they don't correspond
    to Mastodon's own internal track numbering (there isn't a simple
    equivalent exposed), they just need to consistently group a track's
    spots together for the longest-track crop feature.

    Returns {spot_pool_index: track_id}, or {} (with a one-time warning)
    if the graph traversal API doesn't behave as expected -- callers
    should then treat every spot's track ID as unusable (-1)."""
    track_id_of = {}
    try:
        next_id = [0]
        for spot in model.getGraph().vertices():
            key = spot.getInternalPoolIndex()
            if key in track_id_of:
                continue
            tid = next_id[0]
            next_id[0] += 1
            stack = [spot]
            track_id_of[key] = tid
            while stack:
                cur = stack.pop()
                for edge in cur.edges():
                    for nb in (edge.getSource(), edge.getTarget()):
                        nk = nb.getInternalPoolIndex()
                        if nk not in track_id_of:
                            track_id_of[nk] = tid
                            stack.append(nb)
        return track_id_of
    except Exception as e:
        log(logger, log_fh, "WARNING: could not compute track IDs from the spot/link graph "
            "(%s) -- TrackID will be -1 for every row this pass, which breaks the "
            "longest-track crop feature. The graph traversal API this relies on "
            "(Spot.edges()/Edge.getSource()/getTarget()) may differ for your Mastodon "
            "version." % e)
        return {}


def _csv_header(columns):
    """The CSV header this script writes -- shared by append_csv_rows
    (only ever writes it once, when the file is brand new) and
    regenerate_csv_rows (writes it every time, since that always
    recreates the whole file). See append_csv_rows for the full
    rationale behind each column, in particular why "Interpolated" is
    always last."""
    return ["ID", "Label", "Frame", "TrackID", "X", "Y", "Z"] + [c[0] for c in columns] + ["Interpolated"]


def _spot_csv_row(spot, track_id, columns):
    """Builds one real-spot CSV row (as a list of already-string-ified
    fields, ready to ",".join() and write) -- shared by append_csv_rows
    and regenerate_csv_rows so both produce byte-for-byte identical rows
    for the same spot. TrackID/X/Y/Z come straight from the spot/graph
    object, not the feature system -- see append_csv_rows for why (and
    why X/Y/Z are NOT simply real micrometers)."""
    tp = spot.getTimepoint()
    x = spot.getDoublePosition(0)
    y = spot.getDoublePosition(1)
    z = spot.getDoublePosition(2)
    r = [str(spot.getInternalPoolIndex()), '"%s"' % spot.getLabel(), str(tp),
         str(track_id), repr(x), repr(y), repr(z)]
    for (nm, proj) in columns:
        try:
            r.append(repr(proj.value(spot)) if proj.isSet(spot) else "")
        except Exception:
            r.append("")
    r.append("0")  # Interpolated -- always False for a real, detected spot
    return tp, r


def append_csv_rows(csv_path, model, columns, min_timepoint, max_timepoint, logger=None, log_fh=None):
    is_new = not os.path.isfile(csv_path)
    fo = open(csv_path, "a")
    if is_new:
        # TrackID/X/Y/Z are pulled directly from the model/spot object below
        # (_compute_track_ids and Spot.getDoublePosition), not through the
        # feature system used for `columns` -- track ID and position aren't
        # Mastodon "features" in that sense, they're intrinsic to the graph/
        # spot itself, so this is both simpler and more reliable than
        # depending on a feature key that may not exist.
        #
        # IMPORTANT, and easy to get wrong (it broke the longest-track crop
        # feature once already): X/Y/Z here are Mastodon's own "world"
        # coordinates -- i.e. spot.getDoublePosition() as seen through
        # whatever ViewRegistration transform omezarr_converter.py
        # wrote into the dataset's XML. That XML deliberately does NOT
        # calibrate in real micrometers (see the long comment in
        # build_bdv_xml there on why X is normalized to 1.0, not real vx),
        # and for a tiled/multi-position dataset it also folds in each
        # setup's tile translation offset. So these are NOT simply real
        # micrometers, and NOT simply local-pixel-index * voxel-size either
        # -- do not assume RADIUS/diameterUm (real micrometers, fed
        # straight to the detector) are in the same unit as these three
        # columns. extract_longest_track_crops() in
        # omezarr_converter.py depends on these three columns
        # existing, and converts them back to a local pixel index via the
        # full inverse ViewRegistration transform (_build_view_transform_
        # index/_world_to_pixel_zyx there) -- not a plain division by
        # voxel size.
        #
        # "Interpolated" is always the LAST column (real spots always "0"
        # here; append_interpolated_csv_rows below writes "1" there) so
        # that a CSV started before that feature existed still parses
        # fine -- csv.DictReader fills a genuinely missing trailing column
        # with None for old rows, which reads as "not interpolated" anyway,
        # exactly the right answer for a row written before this existed.
        fo.write(",".join(_csv_header(columns)) + "\n")

    graph = model.getGraph()
    track_ids = _compute_track_ids(model, logger, log_fh)
    rows = []
    for spot in graph.vertices():
        tp, r = _spot_csv_row(spot, track_ids.get(spot.getInternalPoolIndex(), -1), columns)
        if tp < min_timepoint or tp > max_timepoint:
            continue
        rows.append((tp, spot.getInternalPoolIndex(), r))
    rows.sort(key=lambda x: (x[0], x[1]))
    for (_t, _i, r) in rows:
        fo.write(",".join(r) + "\n")
    fo.close()
    return len(rows)


def regenerate_csv_rows(csv_path, model, columns, logger=None, log_fh=None):
    """Fully REWRITES csv_path from the model's CURRENT state -- every
    real spot in the graph, at every timepoint, not just whatever's new
    since the last incremental pass.

    This exists because append_csv_rows -- and the whole incremental-
    tracking design -- only ever ADDS rows for a specific NEW timepoint
    range; it never revisits a timepoint already in the file. That's the
    right behavior for the normal case (a live-append dataset getting
    more timepoints over time), but it means a manual correction made
    directly in Mastodon's own GUI (fixing a track that came out broken,
    moving a misplaced spot, deleting a false detection, ...) never
    reaches the CSV on its own -- the file just keeps the stale rows
    from before the edit, silently out of sync with the actual project,
    and the longest-track crop keeps reading that stale data. This is
    the fix: a full rewrite that always reflects exactly what's in the
    project right now, whatever put it there -- automated tracking or a
    manual fix.

    Called from main() when the .mastodon project's mtime is newer than
    the CSV's (see there) -- i.e. specifically when something touched
    the project without a matching CSV update following it, which a
    manual edit is the main way to cause. Harmless to call any other
    time too (idempotent -- produces the same file if nothing's
    actually changed), just not needed then.

    Returns the number of real-spot rows written (not counting any
    interpolated rows -- append_interpolated_csv_rows adds those fresh
    afterward, against this regenerated file, so gap-interpolation stays
    correct against whatever the manual edit changed too)."""
    track_ids = _compute_track_ids(model, logger, log_fh)
    rows = []
    for spot in model.getGraph().vertices():
        tp, r = _spot_csv_row(spot, track_ids.get(spot.getInternalPoolIndex(), -1), columns)
        rows.append((tp, spot.getInternalPoolIndex(), r))
    rows.sort(key=lambda x: (x[0], x[1]))
    with open(csv_path, "w") as fo:
        fo.write(",".join(_csv_header(columns)) + "\n")
        for (_t, _i, r) in rows:
            fo.write(",".join(r) + "\n")
    return len(rows)


def _existing_csv_track_frames(csv_path):
    """Returns the set of (track_id, frame) pairs already present in
    csv_path -- real spot rows AND any interpolated rows an earlier call
    to append_interpolated_csv_rows already added. Used there to avoid
    inserting a duplicate interpolated row for a gap that was already
    filled in a previous tracking pass (a separate JVM launch, normally --
    see append_interpolated_csv_rows for why interpolation has to re-scan
    the whole graph every time rather than working off any one pass's own
    timepoint window). Returns an empty set if the file doesn't exist yet
    (nothing to have already covered)."""
    covered = set()
    if not os.path.isfile(csv_path):
        return covered
    with open(csv_path, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                covered.add((int(row["TrackID"]), int(row["Frame"])))
            except (KeyError, ValueError, TypeError):
                continue
    return covered


def append_interpolated_csv_rows(csv_path, model, columns, logger=None, log_fh=None):
    """Fills in gap-closing gaps left in csv_path by linearly interpolating
    spot position for the missing intermediate timepoints -- the same
    idea as Fiji's own "Plugins > Spots management > Transform spots >
    Interpolate missing spots" command (see
    https://mastodon.readthedocs.io/en/latest/docs/partC/tomancak/
    spotsmanagement.html: "Spots are considered missing[...] if there is
    a gap of more than one time point between two spots that are
    connected by a link[...] interpolated by linearly interpolating their
    position[...] between the two spots.").

    Reimplemented directly against the CSV here rather than by invoking
    that actual (third-party "Tomancak" add-on) command, for two reasons:
    it isn't part of Mastodon's own scripting API this script already
    relies on (docs/partA/scripting_mastodon.html doesn't document a
    scripting entry point for it, unlike everything else this script
    calls, all of which is confirmed against that page or infoDetectors()/
    infoLinkers() output), and unlike a wrong detector/linker SETTING key
    (which just logs a warning and falls back to a default -- see
    run_tracking_increment), a wrong guess at an unconfirmed plugin CLASS
    name would either hard-error the whole script or -- worse -- risk
    leaving the .mastodon project half-edited. So this only ever touches
    the exported CSV; no spot is ever added to the actual .mastodon
    project/model graph. It also only interpolates X/Y/Z position, not
    the ellipsoid/covariance the real command also interpolates, since
    nothing downstream of this CSV -- in particular the longest-track
    crop in omezarr_converter.py, the reason this CSV exists at
    all -- uses spot radius/shape, only position.

    Every inserted row has TrackID set to whichever track the two spots
    around the gap belong to (see _compute_track_ids), a synthetic
    negative ID (real spot IDs -- Mastodon pool indices -- are always
    >= 0, so these can never collide), Label "interpolated", and
    Interpolated=1 (a real spot's row is always Interpolated=0 --
    see append_csv_rows) so they're easy to tell apart or filter out
    downstream. Any feature columns (the same `columns` passed to
    append_csv_rows) are left blank, same as an unset feature on a real
    spot.

    Idempotent, including across SEPARATE tracking passes/process
    launches (the normal case for a live-append dataset -- each one is a
    fresh JVM with no memory of what an earlier pass already did): reads
    back which (TrackID, Frame) pairs csv_path already has
    (_existing_csv_track_frames) before deciding what's still missing, so
    calling this again never inserts the same interpolated point twice --
    and a gap that only becomes fully resolvable once a LATER pass
    finally links across it still gets filled in on that later pass, not
    missed. Scans the WHOLE graph every call, not scoped to any one
    pass's own timepoint window, since a gap's missing frames have no
    real spot to bound them by in the first place.

    Returns how many interpolated rows were newly added."""
    covered = _existing_csv_track_frames(csv_path)
    track_ids = _compute_track_ids(model, logger, log_fh)
    n_feature_columns = len(columns)

    new_rows = []  # (frame, track_id, row_fields) -- sorted before writing, like append_csv_rows
    seen_edges = set()
    next_synthetic_id = [-1]
    graph = model.getGraph()
    for spot in graph.vertices():
        for edge in spot.edges():
            src = edge.getSource()
            tgt = edge.getTarget()
            edge_key = tuple(sorted((src.getInternalPoolIndex(), tgt.getInternalPoolIndex())))
            if edge_key in seen_edges:
                continue  # spot.edges() is incoming+outgoing -- seen once from each endpoint
            seen_edges.add(edge_key)

            if src.getTimepoint() <= tgt.getTimepoint():
                earlier, later = src, tgt
            else:
                earlier, later = tgt, src
            gap = later.getTimepoint() - earlier.getTimepoint()
            if gap <= 1:
                continue  # directly adjacent (or same timepoint) -- nothing missing on this link

            track_id = track_ids.get(earlier.getInternalPoolIndex(), -1)
            if track_id < 0:
                continue  # see _compute_track_ids -- can't attribute this gap to a track

            ex = (earlier.getDoublePosition(0), earlier.getDoublePosition(1),
                  earlier.getDoublePosition(2))
            lx = (later.getDoublePosition(0), later.getDoublePosition(1),
                  later.getDoublePosition(2))
            for tp in range(earlier.getTimepoint() + 1, later.getTimepoint()):
                if (track_id, tp) in covered:
                    continue  # already written, this call or an earlier pass
                f = float(tp - earlier.getTimepoint()) / gap
                x = ex[0] + f * (lx[0] - ex[0])
                y = ex[1] + f * (lx[1] - ex[1])
                z = ex[2] + f * (lx[2] - ex[2])
                sid = next_synthetic_id[0]
                next_synthetic_id[0] -= 1
                r = [str(sid), '"interpolated"', str(tp), str(track_id), repr(x), repr(y), repr(z)]
                r.extend([""] * n_feature_columns)
                r.append("1")  # Interpolated
                new_rows.append((tp, track_id, r))
                covered.add((track_id, tp))  # don't insert this exact point twice within this call

    if not new_rows:
        return 0
    new_rows.sort(key=lambda item: (item[0], item[1]))
    with open(csv_path, "a") as fo:
        for (_tp, _tid, r) in new_rows:
            fo.write(",".join(r) + "\n")
    return len(new_rows)


def run_tracking_increment(mamut, logger, log_fh, detect_from, detect_to, link_from, link_to):
    trackmate = mamut.createTrackMate()

    if detectorType == "stardist":
        trackmate.useDetector("StarDist detector")
        # Imported here (rather than at module load time, alongside the
        # org.mastodon.mamut import at the top of this file) so a "dog" run
        # -- still the common case -- never needs mastodon-deep-lineage
        # installed/on the update sites at all; only a "stardist" run does.
        from org.mastodon.mamut.detection.stardist import StarDist
        try:
            model_type = StarDist.ModelType.valueOf(starDistModelType)
        except Exception as e:
            log(logger, log_fh, "WARNING: unknown starDistModelType '%s' (%s) -- falling back to "
                "DEMO. Valid values: DEMO, PLANT_NUCLEI_3D, FLUO_2D, CHO_CELLS_2D, "
                "NUCLEI_BOUNDARY_2D, SOSPIM_3D, CONFOCAL_3D, SPINNING_DISK_3D."
                % (starDistModelType, e))
            model_type = StarDist.ModelType.DEMO
        detector_settings = {
            "SETUP": setupId,
            "MIN_TIMEPOINT": detect_from,
            "MAX_TIMEPOINT": detect_to,
            "starDistModelType": model_type,
            "starDistProbThreshold": starDistProbThreshold,
            "starDistNmsThreshold": starDistNmsThreshold,
            "starDistEstimatedDiameterXY": starDistEstimatedDiameterXY,
            "starDistEstimatedDiameterZ": starDistEstimatedDiameterZ,
            # Not operator-tunable -- these describe the chosen model
            # itself, so they're derived from it, mirroring what the
            # Mastodon GUI's own StarDistDetectorDescriptor.persistSettings()
            # does rather than taking them from the JSON.
            "starDistExpectedDiameterXY": model_type.getExpectedDiameterXY(),
            "starDistExpectedDiameterZ": model_type.getExpectedDiameterZ(),
        }
    else:
        if detectorType != "dog":
            log(logger, log_fh, "WARNING: unknown detectorType '%s' -- falling back to \"dog\" "
                "(Advanced DoG detector)." % detectorType)
        trackmate.useDetector("Advanced DoG detector")
        detector_settings = {
            "RADIUS": diameterUm / 2.0,
            "THRESHOLD": qualityThreshold,
            "DETECTION_TYPE": detectType,
            "ADD_BEHAVIOR": addBehavior,
            "SETUP": setupId,
            "MIN_TIMEPOINT": detect_from,
            "MAX_TIMEPOINT": detect_to,
        }
    for key, value in detector_settings.items():
        try:
            trackmate.setDetectorSetting(key, value)
        except Exception as e:
            log(logger, log_fh, "WARNING: could not set detector setting %s=%s (%s). "
                "Run trackmate.infoDetectors() in the Script Editor to check the "
                "exact key/value your Mastodon version expects." % (key, value, e))

    trackmate.useLinker("LAP Linker")
    linker_settings = {
        "LINKING_MAX_DISTANCE": linkingMaxDistanceUm,
        "ALLOW_GAP_CLOSING": allowGapClosing,
        "GAP_CLOSING_MAX_DISTANCE": gapClosingMaxDistanceUm,
        "MAX_FRAME_GAP": maxFrameGap,
        "ALLOW_TRACK_SPLITTING": allowTrackSplitting,
        "SPLITTING_MAX_DISTANCE": splittingMaxDistanceUm,
        "ALLOW_TRACK_MERGING": allowTrackMerging,
        "MERGING_MAX_DISTANCE": mergingMaxDistanceUm,
        "MIN_TIMEPOINT": link_from,
        "MAX_TIMEPOINT": link_to,
    }
    for key, value in linker_settings.items():
        try:
            trackmate.setLinkerSetting(key, value)
        except Exception as e:
            log(logger, log_fh, "WARNING: could not set linker setting %s=%s (%s). "
                "Run trackmate.infoLinkers() in the Script Editor to check the "
                "exact key/value your Mastodon version expects." % (key, value, e))

    # trackmate.run() returns a boolean (Mastodon's TrackMateProxy.run():
    # "true if tracking completed successful[ly]. An error message will be
    # printed otherwise.") -- caller (main(), in the loop over `plans`)
    # uses this to decide whether it's safe to advance
    # state["lastTrackedTimepoint"] past detect_to. Previously this return
    # value was silently discarded, so a detector/linker failure (e.g.
    # StarDist's Python environment failing to install over a blocked/
    # misconfigured network connection) still got recorded as "tracked" --
    # 0 spots, but the timepoint range was marked done and never retried.
    run_ok = trackmate.run()
    return trackmate, bool(run_ok)


def main():
    # setupId is a module-level value parsed from the JSON params (see
    # near the top of this file); the "auto-correct to the only available
    # channel" fallback below reassigns it, and without this declaration
    # that reassignment would make Python/Jython treat setupId as local to
    # this ENTIRE function -- breaking the earlier read of it (the
    # declared_setup_ids check) with "referenced before assignment", since
    # that read happens before the conditional reassignment further down.
    global setupId
    base, _ext = os.path.splitext(xmlPath)
    resolved_mastodon = mastodonPath if mastodonPath else base + ".mastodon"
    resolved_csv = csvPath if csvPath else base + "_tracked.csv"
    resolved_log = logPath if logPath else base + "_tracking.log"
    state_path = resolved_mastodon + ".track_state.json"

    log_fh = None
    if writeLog:
        log_folder = os.path.dirname(resolved_log)
        if log_folder and not os.path.isdir(log_folder):
            os.makedirs(log_folder)
        log_fh = open(resolved_log, "a")

    class _NullLogger(object):
        def info(self, msg):
            print(msg)
    logger = _NullLogger()
    log(logger, log_fh, "--- Mastodon incremental tracking pass ---")
    log(logger, log_fh, "XML: %s" % xmlPath)

    if forceRetrack:
        # Deliberately a hard reset, not an attempt to merge/overwrite in
        # place -- re-running detection+linking directly on top of an
        # existing model would just pile duplicate spots on top of the old
        # ones rather than cleanly replacing them, and there's no reliable
        # way from here to tell which spots came from automated tracking
        # (safe to discard) versus a manual correction (the whole thing
        # this would otherwise clobber anyway, so no attempt is made to
        # spare it -- see the JSON-param comment above on why this is
        # off by default). Removes the project, its tracking-state
        # sidecar, and the exported CSV (which would otherwise mix stale
        # rows from the discarded project with fresh ones from the redo)
        # so the rest of this pass proceeds exactly like a brand new
        # dataset that's never been tracked before.
        removed = []
        for p in (resolved_mastodon, state_path, resolved_csv):
            if os.path.isfile(p):
                try:
                    os.remove(p)
                    removed.append(os.path.basename(p))
                except Exception as e:
                    log(logger, log_fh, "WARNING: \"Re-track timepoints already done\" couldn't "
                        "remove %s (%s) -- continuing anyway, but this pass may not end up "
                        "fully fresh." % (p, e))
        if removed:
            log(logger, log_fh, "\"Re-track timepoints already done\" is on -- removed %s and "
                "starting completely fresh." % ", ".join(removed))

    if regenerateCsvOnly:
        # Deliberately short-circuits BEFORE read_timepoint_completeness/
        # plan_tracking_runs -- no detection/linking is even considered
        # here, only ever a rewrite of the CSV from whatever's already in
        # the project. Distinct from the automatic mtime-based regenerate
        # a normal "nothing new to track" pass does on its own further
        # down: this is for triggering it explicitly and immediately, on
        # demand (the GUI's "Regenerate CSV" button), rather than waiting
        # on that heuristic or a next scan/poll.
        if not (os.path.isfile(resolved_mastodon)
                and mastodon_project_matches_dataset(resolved_mastodon, xmlPath)):
            log(logger, log_fh, "\"Regenerate CSV\" requested, but there's no existing "
                ".mastodon project for this dataset yet (or it doesn't match the current XML) "
                "-- nothing to regenerate the CSV from. Run a normal tracking pass first.")
        else:
            mamut = Mamut.open(resolved_mastodon, context)
            logger = mamut.getLogger()
            if computeFeaturesEachUpdate:
                log(logger, log_fh, "Recomputing features before regenerating the CSV ...")
                try:
                    mamut.computeFeatures(*spot_keys)
                except Exception as e:
                    log(logger, log_fh, "WARNING: feature computation failed (%s)." % e)
            columns = resolve_stable_feature_columns(resolved_csv, mamut.getModel(), logger, log_fh)
            n_regenerated = regenerate_csv_rows(resolved_csv, mamut.getModel(), columns,
                                                  logger, log_fh)
            log(logger, log_fh, "CSV regenerated: rewrote %s from the project's current state "
                "(%d spot(s))%s." %
                (os.path.basename(resolved_csv), n_regenerated,
                 " with freshly computed features" if computeFeaturesEachUpdate
                 else " (feature computation is off -- feature columns left blank)"))
            if interpolateMissingSpots:
                n_interpolated = append_interpolated_csv_rows(resolved_csv, mamut.getModel(),
                                                                columns, logger, log_fh)
                if n_interpolated:
                    log(logger, log_fh, "Interpolate missing spots: filled %d gap-closed "
                        "timepoint(s) into %s." %
                        (n_interpolated, os.path.basename(resolved_csv)))
                else:
                    log(logger, log_fh, "Interpolate missing spots: no gaps to fill.")
        if log_fh:
            log_fh.close()
        if closeOnFinish:
            JSystem.exit(0)
        return

    total_declared, complete_timepoints = read_timepoint_completeness(xmlPath)
    if total_declared is None:
        log(logger, log_fh, "Could not read/parse the XML yet (mid-write?) -- skipping this pass.")
        if log_fh:
            log_fh.close()
        if closeOnFinish:
            JSystem.exit(0)
        return

    # Catches a stale/wrong "Channel to track" (setupId) -- most often left
    # over from an earlier, different (e.g. multi-channel) dataset via the
    # detector's "Remember" -- BEFORE it ever reaches Mastodon's own
    # detector code, where it instead surfaces as a bare
    # "IndexOutOfBoundsException: Index: N, Size: M" giving no hint of what
    # the actual problem is. declared_setup_ids is None (not empty) if the
    # XML couldn't be checked -- treated as "can't tell, proceed and let it
    # fail its own way if it's actually going to" rather than blocking a
    # pass that might be perfectly fine.
    declared_setup_ids = read_declared_setup_ids(xmlPath)
    if declared_setup_ids is not None and setupId not in declared_setup_ids:
        if len(declared_setup_ids) == 1:
            # Unambiguous: there's only one channel/setup this dataset could
            # possibly mean, so a mismatched "Channel to track" -- almost
            # always stale via the detector's "Remember" checkbox from an
            # earlier, different (multi-channel) dataset -- has exactly one
            # sensible correction. Auto-correcting here (rather than only
            # in the GUI) also covers headless/manually-run invocations of
            # this script directly.
            (only_setup_id,) = declared_setup_ids
            log(logger, log_fh, "WARNING: \"Channel to track\" is set to %d, but this dataset "
                "only declares channel/setup %d -- most likely left over from an earlier, "
                "different (e.g. multi-channel) dataset via the detector's \"Remember\" "
                "checkbox. Since %d is this dataset's only channel, using it automatically for "
                "this run; fix \"Channel to track\" on the Mastodon tab to stop seeing this "
                "warning." % (setupId, only_setup_id, only_setup_id))
            setupId = only_setup_id
        else:
            # Ambiguous with 2+ real channels -- guessing wrong here would
            # silently track the wrong channel instead of just failing
            # loudly, so this stays a hard stop rather than an auto-pick.
            log(logger, log_fh, "ERROR: \"Channel to track\" is set to %d, but this dataset only "
                "declares channel(s)/setup(s) %s -- most likely left over from an earlier, "
                "different (e.g. multi-channel) dataset via the detector's \"Remember\" checkbox. "
                "Fix \"Channel to track\" on the Mastodon tab (0 is the first/only channel for a "
                "single-channel dataset) and try again." %
                (setupId, sorted(declared_setup_ids)))
            if log_fh:
                log_fh.close()
            if closeOnFinish:
                JSystem.exit(1)
            return

    state = load_state(state_path)
    last_tracked = state.get("lastTrackedTimepoint", -1)

    plans = plan_tracking_runs(complete_timepoints, last_tracked)
    if not plans:
        log(logger, log_fh, "Nothing new to track (%d of %d currently-declared timepoints are "
            "complete; already tracked through timepoint %d)." %
            (len(complete_timepoints), total_declared, last_tracked))
        # Even with nothing NEW to track, still worth checking whether the
        # CSV needs to be brought back in sync with the project -- and, if
        # that option is on, checking for gap-closing gaps to interpolate.
        # Both need an existing, matching .mastodon project to check
        # against; skipped (rather than creating one just to find it
        # empty) if there isn't one yet -- nothing has been tracked at all
        # yet in that case, so there's nothing to sync or interpolate
        # either.
        if (writeCsv and os.path.isfile(resolved_mastodon)
                and mastodon_project_matches_dataset(resolved_mastodon, xmlPath)):
            mamut = Mamut.open(resolved_mastodon, context)
            logger = mamut.getLogger()
            columns = resolve_stable_feature_columns(resolved_csv, mamut.getModel(), logger, log_fh)
            # The CSV only ever gets ADDED to for genuinely new timepoints
            # (see append_csv_rows/regenerate_csv_rows above) -- so if the
            # .mastodon project's own mtime is newer than the CSV's, the
            # most likely explanation is that something changed the
            # project directly (a manual correction made in Mastodon's own
            # GUI is the main way this happens) without a tracking pass
            # following it to update the CSV to match. Regenerating fully
            # from the project's current state picks that back up -- see
            # regenerate_csv_rows for the full story (this is the fix for
            # exactly that: a manually-fixed track being silently ignored
            # by the longest-track crop because the CSV never changed).
            csv_stale = (not os.path.isfile(resolved_csv)
                        or os.path.getmtime(resolved_mastodon) > os.path.getmtime(resolved_csv))
            if csv_stale:
                n_regenerated = regenerate_csv_rows(resolved_csv, mamut.getModel(), columns,
                                                      logger, log_fh)
                log(logger, log_fh, "%s is newer than %s -- regenerated it fully from the "
                    "project's current state (%d spot(s)), picking up any changes made "
                    "directly in Mastodon (e.g. a manual track correction) since the CSV was "
                    "last written." %
                    (os.path.basename(resolved_mastodon), os.path.basename(resolved_csv),
                     n_regenerated))
            if interpolateMissingSpots:
                n_interpolated = append_interpolated_csv_rows(resolved_csv, mamut.getModel(),
                                                                columns, logger, log_fh)
                if n_interpolated:
                    log(logger, log_fh, "Interpolate missing spots: filled %d gap-closed "
                        "timepoint(s) into %s." % (n_interpolated, os.path.basename(resolved_csv)))
                else:
                    log(logger, log_fh, "Interpolate missing spots: no gaps to fill.")
        if log_fh:
            log_fh.close()
        if closeOnFinish:
            JSystem.exit(0)
        return

    try:
        # --- open or (re)create the project, now that we know there's work to do ---
        if os.path.isfile(resolved_mastodon) and mastodon_project_matches_dataset(resolved_mastodon, xmlPath):
            mamut = Mamut.open(resolved_mastodon, context)
        else:
            if os.path.isfile(resolved_mastodon):
                log(logger, log_fh, "Existing .mastodon project does not match this dataset "
                    "(or could not be verified) -- starting a fresh project.")
            else:
                log(logger, log_fh, "No existing .mastodon project -- creating a new one.")
            mamut = Mamut.newProject(xmlPath, context)
            mamut.saveAs(resolved_mastodon)
            state = {"lastTrackedTimepoint": -1}
            last_tracked = -1
            # A fresh project has nothing tracked yet regardless of what the
            # sidecar said -- replan against last_tracked=-1 so the very first
            # run isn't skipped if state.json somehow already existed.
            plans = plan_tracking_runs(complete_timepoints, last_tracked)

        logger = mamut.getLogger()

        # Uncomment once, interactively, to double check exact setting keys for
        # your installed Mastodon version:
        # tm = mamut.createTrackMate()
        # tm.infoDetectors()
        # tm.infoLinkers()

        n_rows_total = 0
        any_csv = False
        for plan in plans:
            detect_from, detect_to = plan["detect_from"], plan["detect_to"]
            link_from, link_to = plan["link_from"], plan["link_to"]
            bridge_note = (("bridging from timepoint %d" % link_from) if link_from == detect_from - 1
                            else "no earlier tracked data to bridge from -- starting fresh here "
                                 "(a timepoint before this was confirmed missing)")
            log(logger, log_fh, "New complete run: detecting+linking %d-%d (%s)." %
                (detect_from, detect_to, bridge_note))

            _trackmate, run_ok = run_tracking_increment(
                mamut, logger, log_fh, detect_from, detect_to, link_from, link_to)

            if not run_ok:
                # See the comment on trackmate.run() in run_tracking_increment
                # for why this check exists. Deliberately does NOT advance
                # state["lastTrackedTimepoint"] or save_state() below --
                # leaving it exactly where it was before this failed attempt
                # means the next pass retries this same range instead of
                # silently treating a failed (0-spot) run as done. Also
                # stops this pass here rather than moving on to any further
                # (later) plans in `plans`, since those were computed
                # assuming this one would succeed and would otherwise try
                # to bridge/link from a timepoint that was never actually
                # detected.
                log(logger, log_fh, "ERROR: detection/linking failed for timepoints %d-%d "
                    "(trackmate.run() reported failure -- see the detector/linker error logged "
                    "just above). NOT marking these timepoints as tracked, so they'll be retried "
                    "-- not silently skipped -- on the next pass. Stopping this pass here." %
                    (detect_from, detect_to))
                mamut.save()
                break

            if writeCsv:
                any_csv = True
                if computeFeaturesEachUpdate:
                    try:
                        mamut.computeFeatures(*spot_keys)
                    except Exception as e:
                        log(logger, log_fh, "WARNING: feature computation failed (%s)." % e)
                columns = resolve_stable_feature_columns(resolved_csv, mamut.getModel(), logger, log_fh)
                n_rows_total += append_csv_rows(resolved_csv, mamut.getModel(), columns,
                                                 detect_from, detect_to, logger, log_fh)

            # Saved after each run (not just once at the very end) so a crash
            # or kill partway through a multi-run pass still keeps whatever
            # runs did complete, instead of re-doing them next time.
            mamut.save()
            state["lastTrackedTimepoint"] = detect_to
            save_state(state_path, state)

            if any_csv:
                log(logger, log_fh, "Tracked timepoints %d-%d (%d spot(s) exported so far this pass). "
                    "Total timepoints tracked so far: %d." %
                    (detect_from, detect_to, n_rows_total, detect_to + 1))
            else:
                log(logger, log_fh, "Tracked timepoints %d-%d. Total timepoints tracked so far: %d." %
                    (detect_from, detect_to, detect_to + 1))

        # Runs once, after every plan this pass has already appended its real
        # spot rows -- not per-plan -- since a gap-closing edge's missing
        # frames aren't bounded by any single plan's own timepoint window (see
        # append_interpolated_csv_rows). Idempotent across passes, so it's
        # safe/cheap to just always run it again here whenever it's on.
        if any_csv and interpolateMissingSpots:
            n_interpolated = append_interpolated_csv_rows(resolved_csv, mamut.getModel(), columns,
                                                            logger, log_fh)
            if n_interpolated:
                log(logger, log_fh, "Interpolate missing spots: filled %d gap-closed timepoint(s) "
                    "into %s." % (n_interpolated, os.path.basename(resolved_csv)))
            else:
                log(logger, log_fh, "Interpolate missing spots: no gaps to fill.")

        # BigDataViewer auto-saves a "<xml-stem>.settings.xml" file (brightness/
        # contrast, bookmarks, ...) next to the dataset XML as a side effect of
        # Mamut.newProject()/Mamut.open() constructing a BDV-backed view above,
        # even though nothing is ever shown on screen here -- there's no
        # interactive viewer session for it to be useful to. NOT deleted here
        # (an earlier version of this script tried to, right at this point) --
        # if that save is wired to a JVM shutdown hook (a common Swing/AWT
        # pattern for "persist state on exit"), it wouldn't have been written
        # YET at this point in the script, only once JSystem.exit(0) below
        # actually starts the JVM's shutdown sequence -- so a delete attempt
        # here would silently do nothing (the file isn't there yet) and then
        # get left behind moments later regardless, which is exactly the
        # "always produced" behavior this was meant to prevent. Cleaned up
        # instead from the GUI side (_track_with_mastodon in
        # Convertodon_gui.py), AFTER the whole Fiji process has been
        # confirmed to have exited -- the only point at which the file (if
        # this JVM was going to write it at all) is guaranteed to already
        # exist, and this process can no longer hold a lock on it.
        if log_fh:
            log_fh.close()
        if closeOnFinish:
            JSystem.exit(0)
    except Exception:
        # Anything above -- most notably a Mastodon/detector crash
        # (e.g. IndexOutOfBoundsException from a "Channel to track"
        # (setupId) that doesn't exist in THIS dataset -- a very
        # common cause if it was left set from an earlier, different
        # (e.g. multi-channel) dataset) -- must still result in this
        # JVM actually exiting. Without this, an uncaught exception
        # here unwinds the script but never reaches the JSystem.exit(0)
        # calls above or below, and nothing else in a headless
        # --run launch tells the JVM to quit -- it just sits there,
        # doing nothing, visible in Task Manager, indistinguishable
        # from a genuine hang until someone kills it by hand.
        import traceback as _tb
        _tb.print_exc()  # still visible in the console/subprocess capture, as before
        if log_fh:
            try:
                _tb.print_exc(file=log_fh)
                log_fh.flush()
            except Exception:
                pass
        if log_fh:
            log_fh.close()
        if closeOnFinish:
            JSystem.exit(1)
        raise


main()
