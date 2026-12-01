#!/usr/bin/env python3
"""
Convertodon_gui.py

A small Tkinter front-end for omezarr_converter.py.

Guides you through the conversion settings (pixel size, timepoint range,
spatial ROI, pyramid/compression options) either for a queue of one or more
inputs, or for a watched folder: tick "Automatically resave new files in
this folder" and it will pick up every new .czi/.nd2/.tif/.tiff file, or Luxendo
dataset folder, dropped into that folder, resave it, and keep polling at
whatever interval (in minutes) you set.

"Convert file(s)" builds a queue: "Add Files..." multi-selects .czi/.nd2/.tif/
.tiff files in one dialog; "Add Folder..." adds a Luxendo dataset as one
entry (auto-detected, even a few levels down), or every .czi/.nd2/.tif/.tiff
file directly inside a plain folder, all at once. The same settings apply
to every queued item; they're converted one after another.

Must sit in the same directory as omezarr_converter.py.

Run:
    python Convertodon_gui.py
"""

# Jens' comment :)

import json
import os
import queue
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import threading
import traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import omezarr_converter as core

# Windows' ProcessPoolExecutor (used by core.convert for the parallel path)
# waits on worker processes via WaitForMultipleObjects, capped at 64 handles
# -- minus a few concurrent.futures reserves for itself, that's a hard
# ceiling of 61 workers; above that core.convert raises "ValueError:
# max_workers must be <= 61" before doing any work. Cap the spinbox here so
# the GUI can't offer a value that's guaranteed to fail on this platform;
# core.convert also clamps defensively for anyone driving it outside this
# GUI (e.g. the CLI), so this is belt-and-suspenders, not the only fix.
_MAX_WORKERS = 61 if os.name == "nt" else 64

# Mastodon Tracking tab: the two detectors mastodon_tracker.py understands
# via its "detectorType" JSON param (see the NOTE ON THE MASTODON SCRIPTING
# API section near the top of that script for how the StarDist name/keys
# below were confirmed). Kept as a display-string <-> JSON-value pair so the
# combobox can show a readable label while the JSON keeps the exact string
# mastodon_tracker.py expects.
_MASTODON_DETECTOR_TYPES = [("Advanced DoG", "dog"), ("StarDist", "stardist")]
_MASTODON_DETECTOR_DISPLAY_TO_JSON = dict(_MASTODON_DETECTOR_TYPES)
_MASTODON_DETECTOR_JSON_TO_DISPLAY = {v: k for k, v in _MASTODON_DETECTOR_TYPES}

# StarDist model choices: display label -> the Java enum constant name
# (org.mastodon.mamut.detection.stardist.StarDist.ModelType) that
# mastodon_tracker.py's "starDistModelType" JSON param expects -- NOT the
# GUI label StarDist's own Mastodon dialog shows. "(3D)" models are hidden
# from the picker when the dataset is 2D and vice versa in Mastodon's own
# GUI; this tab doesn't have that per-dataset context, so all of them are
# always offered here -- picking a 3D-only model for 2D data (or vice
# versa) fails loudly from Mastodon's own StarDistModelException rather
# than silently, so it's a safe thing to leave to the user.
_STARDIST_MODELS = [
    ("Default Model (2D/3D)", "DEMO"),
    ("Plant Nuclei (3D)", "PLANT_NUCLEI_3D"),
    ("Fluorescence Nuclei Segmentation (2D)", "FLUO_2D"),
    ("CHO mitotic rounding, brightfield (2D)", "CHO_CELLS_2D"),
    ("Nuclei Segmentation Boundary (2D)", "NUCLEI_BOUNDARY_2D"),
    ("SoSPIM - DAPI/SOX2 (3D)", "SOSPIM_3D"),
    ("Confocal - FUCCI label (3D)", "CONFOCAL_3D"),
    ("Spinning Disk - DAPI (3D)", "SPINNING_DISK_3D"),
]
_STARDIST_MODEL_DISPLAY_TO_ENUM = dict(_STARDIST_MODELS)
_STARDIST_MODEL_ENUM_TO_DISPLAY = {v: k for k, v in _STARDIST_MODELS}


class Nd2SeriesTarget:
    """A pseudo-'path' representing one series within a numbered-ND2-series
    folder (see core.find_numbered_nd2_series -- files named
    Time#####_<series>[_Seq####].nd2). Several of these can share the same
    underlying watched folder, each tracked completely independently
    (own inflight/processed-file state, own .ome.zarr/.xml) -- used
    everywhere a real Path would otherwise be, via the _target_* dispatch
    helpers below."""
    __slots__ = ("folder", "series")

    def __init__(self, folder, series):
        self.folder = Path(folder)
        self.series = series

    @property
    def name(self):
        return f"{self.folder.name}/{self.series}"

    def __eq__(self, other):
        return (isinstance(other, Nd2SeriesTarget)
                and self.folder == other.folder and self.series == other.series)

    def __hash__(self):
        return hash((str(self.folder), self.series))

    def __repr__(self):
        return f"Nd2SeriesTarget({self.folder!r}, {self.series!r})"


_ND2_SERIES_QUEUE_SEP = "::nd2series::"


def _encode_nd2_series_queue_entry(folder, series):
    """String form of an Nd2SeriesTarget suitable for the input queue,
    which is a list of plain strings throughout (dedup keys, per-file
    settings dicts, etc. are all keyed by string) -- see
    _decode_queue_entry for the reverse."""
    return f"{folder}{_ND2_SERIES_QUEUE_SEP}{series}"


def _decode_queue_entry(path_str):
    """A queue entry string -> either a plain Path, or an Nd2SeriesTarget
    if it was created by _encode_nd2_series_queue_entry."""
    path_str = str(path_str)
    if _ND2_SERIES_QUEUE_SEP in path_str:
        folder_str, series = path_str.split(_ND2_SERIES_QUEUE_SEP, 1)
        return Nd2SeriesTarget(folder_str, series)
    return Path(path_str)


def _auto_append_mode(target):
    """True for Luxendo folders and numbered-ND2-series entries -- these
    are inherently "might have grown since last time", so skipping
    already-written views is always safe/correct there, not just an option.
    False for a plain single file, where re-running Convert means "redo
    it", not "resume it"."""
    if isinstance(target, Nd2SeriesTarget):
        return True
    return isinstance(target, Path) and target.is_dir()


def _find_nd2_series_targets(folder):
    """Every Nd2SeriesTarget candidate for a watched folder: numbered-ND2
    series found directly inside it, plus (one level down) inside any of
    its subfolders -- so 'watch folder' can point either directly at a
    folder full of Time#####_....nd2 files, or at a parent containing
    several such folders, matching how Luxendo folders are already found
    either way."""
    targets = [Nd2SeriesTarget(folder, s) for s in core.find_numbered_nd2_series(folder)]
    for sub in sorted(p for p in folder.iterdir() if p.is_dir()):
        targets.extend(Nd2SeriesTarget(sub, s) for s in core.find_numbered_nd2_series(sub))
    return targets


def _target_convert(target, **kwargs):
    if isinstance(target, Nd2SeriesTarget):
        return core.convert(target.folder, nd2_series=target.series, **kwargs)
    return core.convert(target, **kwargs)


def _target_output_paths(target, output_dir, subfolder):
    if isinstance(target, Nd2SeriesTarget):
        return core.compute_output_paths(target.folder, output_dir, subfolder,
                                          name_override=target.series)
    return core.compute_output_paths(target, output_dir, subfolder)


def _target_output_xmls(target, output_dir, subfolder):
    """Every existing output XML for a target: the combined one, or -- if
    it was converted with 'separate dataset per tile' -- every per-tile XML
    listed in its .tiles.json manifest. Empty list if not converted yet."""
    zarr_path, xml_path = _target_output_paths(target, output_dir, subfolder)
    manifest = core.read_split_manifest(xml_path)
    if manifest is not None:
        _complete, outputs = manifest
        return [x for z, x in outputs if z.exists() and x.exists()]
    return [xml_path] if (zarr_path.exists() and xml_path.exists()) else []


def _target_fingerprint(target):
    """(total_size, latest_mtime) across just the files belonging to one
    series -- not the whole folder, since other series (or files not yet
    forming a complete timepoint) sharing that folder shouldn't affect
    this series' own quiet-period check."""
    if isinstance(target, Nd2SeriesTarget):
        files = core.find_numbered_nd2_series(target.folder).get(target.series, {})
        if not files:
            raise OSError(f"no files found for series '{target.series}' in '{target.folder}'")
        total_size, latest_mtime = 0, 0.0
        for p in files.values():
            st = p.stat()
            total_size += st.st_size
            latest_mtime = max(latest_mtime, st.st_mtime)
        return total_size, latest_mtime
    return App._path_fingerprint(target)

# The Fiji/Jython script that does the actual Mastodon detection+linking,
# one incremental catch-up pass per call. Must sit next to this file (same
# as omezarr_converter.py already does).
MASTODON_TRACK_SCRIPT = Path(__file__).resolve().parent / "mastodon_tracker.py"
# How often the poll loop in _track_with_mastodon checks on a running pass
# (pumping output, updating the heartbeat) -- not a timeout, just a check
# interval.
MASTODON_POLL_INTERVAL_SEC = 5

# How long to wait, after the script's own output already confirmed a
# tracking pass genuinely finished ("Tracked timepoints..."/"Nothing new to
# track..."/"CSV regenerated..."), before giving up on the wrapping Fiji
# process exiting on its own and killing it directly.
#
# History here: a version of this grace-kill was tried once already and
# reverted, over concern that a hard kill mid-shutdown could corrupt a
# shared, install-wide Fiji cache/config file and cause a LATER, unrelated
# launch to hang during plugin discovery -- and because it only killed the
# single PID it held a handle to, risking leaving an orphaned child java(w)
# process behind if Fiji's native launcher spawns one rather than exec'ing
# in place (unconfirmed either way at the time).
#
# Real-world logs since then showed the actual, confirmed failure mode is
# worse than that risk: a hung-but-confirmed-complete pass never exits, its
# xml_path stays marked in-flight forever, and every later scan for that
# file is silently refused ("already has a tracking pass queued or running")
# -- indefinitely, with no self-recovery, until someone manually kills it in
# Task Manager. That manual kill is exactly what this automates -- via
# _kill_process_tree (also used by the Stop Tracking button), which kills
# the whole process tree via `taskkill /T /F` on Windows rather than a
# single PID, directly addressing the orphaned-child-process risk above.
# The shared-cache-corruption risk isn't fully ruled out, but weighed
# against a pipeline that otherwise never recovers on its own, a bounded,
# generous grace period (comfortably longer than any legitimate final
# save/shutdown should ever take) is the better trade-off.
MASTODON_LAUNCHER_GRACE_SEC = 30

# Where the "Remember this path" Fiji-executable setting lives -- a dotfile
# in the user's home directory, so it's per-user even when this GUI/core
# script pair itself sits on a shared/network drive (as it may well do).
APP_SETTINGS_PATH = Path.home() / ".czi_bigstitcher_gui_settings.json"


def _load_app_settings():
    try:
        with open(APP_SETTINGS_PATH, "r") as f:
            data = json.load(f)
        return data if isinstance(data, dict) else {}
    except Exception:
        return {}


def _save_app_settings(settings):
    try:
        with open(APP_SETTINGS_PATH, "w") as f:
            json.dump(settings, f, indent=2)
    except Exception:
        pass  # never let a settings-save failure interrupt the actual work


def _resolve_tk_color(widget, color_name):
    """Resolves any color Tk understands -- "#rrggbb" or a symbolic/system
    name (e.g. Windows' "SystemButtonFace", which is what
    ttk.Style().lookup(...) returns for a themed background rather than a
    hex string) -- to a plain "#rrggbb" string, via the given widget's
    connection to the display. Needed before _blend_hex_colors, which only
    understands hex."""
    r, g, b = widget.winfo_rgb(color_name)  # each 0-65535
    return "#{:02x}{:02x}{:02x}".format(r // 256, g // 256, b // 256)


def _blend_hex_colors(fg_hex, bg_hex, alpha):
    """Tk widgets have no real alpha channel -- a button can't actually be
    "50% transparent". This fakes that look by blending `fg_hex` toward
    `bg_hex` (the color it visually sits on) by `alpha` (0 = bg_hex, 1 =
    fg_hex), the same math a real semi-transparent layer would produce
    against an opaque background. Both must already be plain "#rrggbb"
    strings -- resolve a symbolic/system color name with _resolve_tk_color
    first. Used for the Convert/Stop button colors -- see
    _build_bottom_bar."""
    fg_hex, bg_hex = fg_hex.lstrip("#"), bg_hex.lstrip("#")
    fg = tuple(int(fg_hex[i:i + 2], 16) for i in (0, 2, 4))
    bg = tuple(int(bg_hex[i:i + 2], 16) for i in (0, 2, 4))
    mixed = tuple(round(alpha * f + (1 - alpha) * b) for f, b in zip(fg, bg))
    return "#{:02x}{:02x}{:02x}".format(*mixed)


def _format_mastodon_param(value):
    """Formats one value for the "key=value,key=value,..." argument string
    a headless `--run script.py "..."` call expects.

    Backslashes are converted to forward slashes FIRST, before quoting --
    ImageJ's headless argument parser treats backslash as a string escape
    character, so a raw Windows path like C:\\Users\\...\\file.xml corrupts
    the quoted string the moment it hits a backslash followed by a letter
    that isn't a recognised escape (\\U, \\S, \\C, ...), which then cascades
    into "Unmatched input" errors for every parameter after it. Forward
    slashes are accepted everywhere else in this pipeline (Windows itself,
    Java/Jython file I/O, and the BDV/SpimData XML, which already stores its
    own paths with forward slashes), so this is safe."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        v = value.replace("\\", "/").replace("'", "\\'")
        return "'" + v + "'"
    return str(value)


class _HiddenDesktopProcess:
    """A subprocess.Popen-alike for a process launched on a dedicated,
    never-displayed Windows desktop, via pywin32's win32process.CreateProcess
    (the stdlib subprocess module has no equivalent -- its STARTUPINFO
    doesn't expose lpDesktop). This is the Windows analogue of running under
    Xvfb on Linux: AWT/Swing sees a real, usable display (so windows CAN be
    constructed -- Mastodon needs this), but that display is never rendered
    anywhere a user could see it, so nothing actually appears on screen
    regardless of whether the app calls setVisible() on its own windows.
    Plain SW_HIDE/STARTF_USESHOWWINDOW does NOT achieve this: it only sets
    the initial nCmdShow hint for a process's own WinMain-style main window,
    which Java's AWT toolkit never consults -- a java.awt.Frame (which
    ImageJ's main window literally is a subclass of) always shows itself
    once .setVisible(True) is called, no matter how the process was
    launched.

    Exposes just enough of the Popen interface (.stdout, .wait(),
    .poll(), .kill(), .returncode) for _track_with_mastodon to use either
    interchangeably."""

    _desktop_name = "CziBigstitcherMastodonDesktop"
    _desktop_ready = False

    def __init__(self, cmd, env=None):
        import win32con
        import win32event
        import win32process
        import win32service
        import pywintypes

        self._win32process = win32process
        self._win32event = win32event

        if not _HiddenDesktopProcess._desktop_ready:
            sa = pywintypes.SECURITY_ATTRIBUTES()
            sa.bInheritHandle = 1
            try:
                win32service.CreateDesktop(
                    self._desktop_name, 0, win32con.MAXIMUM_ALLOWED, sa)
            except Exception:
                pass  # already exists from an earlier call -- fine, reused by name
            _HiddenDesktopProcess._desktop_ready = True

        startupinfo = win32process.STARTUPINFO()
        startupinfo.lpDesktop = self._desktop_name
        startupinfo.dwFlags |= win32process.STARTF_USESHOWWINDOW
        startupinfo.wShowWindow = win32con.SW_HIDE

        command_line = subprocess.list2cmdline(cmd)
        # env (a name->value mapping, or None to inherit ours as-is) is
        # passed straight through to CreateProcess -- see
        # _launch_mastodon_process for why this matters: giving each
        # concurrently-launched Fiji its own private TEMP/TMP is what
        # actually keeps them from finding each other via ImageJ's
        # single-instance RMI mechanism.
        (self.hProcess, self._hThread, self.pid, _tid) = win32process.CreateProcess(
            None, command_line, None, None, False,
            win32con.CREATE_NEW_CONSOLE, env, None, startupinfo)
        self.stdout = None  # no console output on this path -- see the log-file fallback
        self.returncode = None

    def wait(self, timeout=None):
        timeout_ms = int(timeout * 1000) if timeout is not None else self._win32event.INFINITE
        result = self._win32event.WaitForSingleObject(self.hProcess, timeout_ms)
        if result == self._win32event.WAIT_TIMEOUT:
            raise subprocess.TimeoutExpired(cmd="(hidden-desktop Fiji process)", timeout=timeout)
        self.returncode = self._win32process.GetExitCodeProcess(self.hProcess)
        return self.returncode

    def poll(self):
        try:
            return self.wait(timeout=0)
        except subprocess.TimeoutExpired:
            return None

    def kill(self):
        try:
            self._win32process.TerminateProcess(self.hProcess, 1)
        except Exception:
            pass

# Default minimum time (seconds) a file's mtime must be untouched before we
# even consider it -- a cheap first filter. The real safeguard is the
# size-stability check in _scan_and_process: a file is only ever processed
# once its size has been identical across two consecutive folder scans, so
# a file that's still being copied/transformed (whatever temporary naming
# or growth pattern the upstream transfer uses) never gets read half-written.
DEFAULT_QUIET_PERIOD_SECONDS = 60
# Single-file input extensions this converter understands, glob patterns --
# used everywhere the GUI searches a folder for files to add.
INPUT_GLOB_PATTERNS = ("*.czi", "*.nd2", "*.tif", "*.tiff")


def _is_companion_member_file(path):
    """True for a TIFF that's one plane-file of an OME companion dataset
    (it sits in a 'Position <N>...' folder -- or that folder's '_max'
    projection sibling -- rather than being a standalone input) so plain
    file discovery never queues it on its own. Those datasets are only ever
    converted as a whole, via their experiment folder."""
    parent = Path(path).parent
    if not core._OME_POSITION_DIR_RE.match(parent.name):
        return False
    if parent.name.lower().endswith("_max"):
        return True
    try:
        return core.find_ome_companion_file(parent) is not None
    except (OSError, ValueError):
        return True


BIGSTITCHER_ROI_HELP = (
    "On (the default): type the crop exactly as BigStitcher's bounding-box dialog shows it "
    "(x/y/z min and max, e.g. 895 / 1,586 -- thousands separators are fine). BigStitcher uses "
    "its own units: one X pixel of the dataset you opened, in every axis, so Z in particular "
    "doesn't match slice numbers (with 0.145 um pixels and 0.2 um Z steps, 151 slices show up "
    "as ~208). Each file's values are converted to its own source pixels/slices using its own "
    "pixel size, so the same box works across files with different calibration. The max value "
    "is treated as inclusive, like BigStitcher shows it.\n\n"
    "\"Dataset was downsampled\": the XY downsampling of the dataset you read the box FROM in "
    "BigStitcher (1 if it wasn't downsampled) -- not the downsampling of the conversion you're "
    "about to run. Isotropic resampling needs no adjustment.\n\n"
    "Assumes a single-tile dataset: for a stitched/tiled one, the box also contains each "
    "tile's offset.\n\n"
    "Off: values are the source file's own pixel/slice indices (end exclusive), as before.")


def _parse_coord(text):
    """Parses a crop coordinate as typed or copied from BigStitcher's
    bounding-box dialog, which shows thousands separators ("1,586"). A comma
    in the exact thousands pattern is dropped; any other comma is treated as
    a decimal separator ("12,5" -> 12.5). Returns a float."""
    t = str(text).strip().replace(" ", "").replace("\u202f", "").replace("\u00a0", "")
    if re.fullmatch(r"-?\d{1,3}(,\d{3})+", t):
        t = t.replace(",", "")
    elif re.fullmatch(r"-?\d{1,3}(\.\d{3})+,\d+", t):
        t = t.replace(".", "").replace(",", ".")
    else:
        t = t.replace(",", ".")
    return float(t)


_CONVERT_PROGRESS_RE = re.compile(r"\[(\d+)/(\d+)\]\s+(?:wrote|FAILED)\s+setup")

# 12x12 anti-aliased play triangle for the Convert/Start watching button.
# Used instead of the "\u25b6" glyph, which several default system fonts
# render as a chunky, visibly-aliased triangle at small button-text sizes;
# this PNG (Tk 8.6+ decodes PNG data natively -- no PIL needed at runtime)
# looks crisp regardless of the platform's font/glyph rendering.
_PLAY_ICON_PNG_B64 = (
    "iVBORw0KGgoAAAANSUhEUgAAAAwAAAAMCAYAAABWdVznAAABHklEQVR4nHWQvUoDURSEv7l3VUgjESTZ"
    "u2mEYJXGhxB9Dp/CQrDwr7OxFvEptFGwFe1sbFMkpBKbNLv3Hgt3ZUniwOnmY+YM/X5/O8/z4+FwuMGv"
    "XH0r5bIsi8DpfD5/GwwGB0CqzwNaAgAkfTvnRmb2GEJ46PV6IyACBmRLAODNLJlZlHTovX8viuKs2+1u"
    "AlW7pluAnZlFYF3SSafTeQ0hHLVqrnzOA5ZSqoBdSbdFUbzkeb4P+P/WECAzMwAz25MUAK0CImDOOQ+U"
    "wDmwM5lM7oGqvUACoqQ1gBjjXUrpejabfbSqxgaoJDlJLqX0DFxOp9OnljHVyWTOOYsxbpnZp5ld1dF/"
    "zzfGRllZll7Shff+Zjwef9XLadHY6Afaim2KenCEjwAAAABJRU5ErkJggg=="
)


_MASTODON_NEW_RUN_RE = re.compile(
    r"^New complete run: detecting\+linking (\d+)-(\d+) \((.+)\)\.$")
_MASTODON_TRACKED_RE = re.compile(
    r"^Tracked timepoints \d+-\d+ \(\d+ spot\(s\) exported so far this pass\)\. "
    r"Total timepoints tracked so far: (\d+)\.$")
_MASTODON_TRACKED_NOCSV_RE = re.compile(
    r"^Tracked timepoints \d+-\d+\. Total timepoints tracked so far: (\d+)\.$")


def _mastodon_friendly_summary(stripped_line):
    """Rewrites the handful of most useful raw stdout lines from
    mastodon_tracker.py (a detect+link run starting, a pass
    finishing) into one plain-English sentence -- the caller prepends
    which file/position it's about. Returns None for anything not worth
    summarizing this way; that raw line is then shown as-is instead
    (subject to the usual verbosity filtering)."""
    m = _MASTODON_NEW_RUN_RE.match(stripped_line)
    if m:
        frm, to, note = m.groups()
        span = f"timepoint {frm}" if frm == to else f"timepoints {frm}-{to}"
        if "bridging from timepoint" in note:
            return f"tracking {span} (continuing from the last tracked timepoint)"
        return f"tracking {span} (starting fresh -- no earlier tracked data to bridge from)"
    m = _MASTODON_TRACKED_RE.match(stripped_line) or _MASTODON_TRACKED_NOCSV_RE.match(stripped_line)
    if m:
        return f"done -- {m.group(1)} timepoint(s) tracked so far"
    if stripped_line == "Nothing new to track.":
        return "nothing new to track"
    return None


_MASTODON_PREFIX = r"^(?:\[mastodon\] )?"
# Every line _pump_stdout reads from the Fiji subprocess's stdout gets a
# "[mastodon] " prefix tacked on before it reaches the log queue (see
# _pump_stdout below) -- including JVM/plugin-discovery boilerplate that,
# on its own (e.g. in a raw terminal), never has that prefix. Patterns for
# that boilerplate need to match it either way, so they're built off this
# shared optional-prefix fragment rather than a bare "^".

_VERBOSE_ONLY_RE = re.compile(
    r"SLF4J\(W\):"
    r"|OpenJDK 64-Bit Server VM warning:"
    rf"|{_MASTODON_PREFIX}\[WARNING\]={{2,}}"
    rf"|{_MASTODON_PREFIX}\[WARNING\] GUI program launched from unknown parent process\."
    rf"|{_MASTODON_PREFIX}\[WARNING\] Console output may be unreliable\."
    rf"|{_MASTODON_PREFIX}\[WARNING\] Not overwriting (name|extension)"
    rf"|{_MASTODON_PREFIX}\s+(proposed|existing) = "
    rf"|{_MASTODON_PREFIX}\[WARNING\] Ignoring invalid argument: --(ij2|console)"
    rf"|{_MASTODON_PREFIX}\[WARNING\] \d+ exceptions? occurred during plugin discovery\."
    rf"|{_MASTODON_PREFIX}\[INFO\] Overriding "
    r"|^Reading ND2 metadata from"
    r"|^Detected dataset: T="
    r"|^Pixel size \(x, y, z\)"
    r"|^Downsampling X/Y by"
    r"|^Isotropic output: resampling"
    r"|^Writing OME-Zarr to"
    r"|^Append mode: \d+ of \d+ view"
    r"|\[xml\] updated .* after timepoint\d+ finished"
    r"|^\s*\[\d+/\d+\] wrote setup"
    r"|^\s*(Zarr dataset:|XML dataset:|Took \d|Open the \.xml directly)"
    r"|^=== Checking .* for new timepoints"
    r"|^=== Mastodon: checking .* for new timepoints to track ==="
    r"|^\[mastodon-watchdog\] .*(grew -- treating as activity|mtime changed -- treating as "
    r"activity|still waiting on)"
    r"|^\[mastodon\] (Detection with|Particle-linking with|Detection completed|"
    r"Particle-linking completed|There is now|Feature computation|Saving to|"
    r"New complete run:|command:|Tracked timepoints|Nothing new to track\.)"
    r"|^\[mastodon-log\] "
)
# Lines matched above are hidden from the log console unless "Show full
# console output" (Advanced tab) is on -- this is purely a display filter:
# nothing is dropped from the actual subprocess, and per-file *_tracking.log
# files (when "Write log" is enabled on the Mastodon tab) still get every
# line regardless of this setting. Deliberately a hide-list rather than an
# allow-list, so a genuinely new/unexpected message (an error, a warning
# that doesn't match one of these known-boilerplate patterns, etc.) always
# stays visible by default instead of risking getting silently swallowed.


class TextRedirector:
    """File-like object so core.convert()'s print() calls land in the GUI
    log instead of a console that may not exist.

    Supports an optional per-thread prefix (set_prefix/clear_prefix) so that
    when several files are being converted at once, each thread's output can
    be tagged with which file it belongs to -- without core.convert() itself
    needing to know anything about it.

    Also doubles as the hook for the conversion progress bar: core.convert()
    was never given a real progress_callback (unlike
    extract_longest_track_crops's), so rather than plumbing one through
    every one of its call paths (sequential, ProcessPoolExecutor, Luxendo/
    live-append...), this just parses the "[done/total] wrote/FAILED
    setup..." lines it's already printing -- accurate for free, no changes
    needed to core.convert() itself. progress_hook(thread_ident, done,
    total) is called whenever such a line is seen; thread_ident is enough
    to tell which of possibly several concurrently-converting files a line
    belongs to, the same way set_prefix/clear_prefix already do for
    labelling log lines."""
    def __init__(self, log_queue, progress_hook=None):
        self.log_queue = log_queue
        self._prefixes = {}  # thread ident -> prefix string
        self.progress_hook = progress_hook

    def set_prefix(self, prefix):
        self._prefixes[threading.get_ident()] = prefix

    def clear_prefix(self):
        self._prefixes.pop(threading.get_ident(), None)

    def write(self, text):
        if not text:
            return
        prefix = self._prefixes.get(threading.get_ident())
        if prefix:
            text = "".join(f"{prefix}{line}" if line.strip() else line
                           for line in text.splitlines(True))
        self.log_queue.put(text)
        if self.progress_hook is not None:
            for line in text.splitlines():
                m = _CONVERT_PROGRESS_RE.search(line)
                if m:
                    self.progress_hook(threading.get_ident(), int(m.group(1)), int(m.group(2)))
                    break  # a single write() call is never more than one progress line in practice

    def flush(self):
        pass


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("CZI / ND2 / TIFF / Lux.h5 -> BigStitcher OME-Zarr")
        self.geometry("1200x800")
        self.minsize(1150, 650)

        self.log_queue = queue.Queue()
        # Tracks whether the last line actually inserted into the log
        # console was blank, so _filter_verbose can collapse the runs of
        # blank spacer lines that core.convert()/mastodon_tracker.py
        # print after nearly every message -- otherwise, once the message
        # lines around them get hidden by verbosity filtering, those spacers
        # pile up into long stretches of empty lines. Starts True so any
        # leading blank line(s) before the first real message are dropped
        # too. Spans across separate queue items/write() calls on purpose,
        # since a "blank line" and the message before it often arrive in
        # different chunks.
        self._log_last_line_blank = True
        self.detection_queue = queue.Queue()  # (generation, silent, path_str, info_or_None, error_or_None)
        self.calib_scan_queue = queue.Queue()  # (path_str, found, vx, vy, vz, error_or_None)
        self.crop_z_calc_queue = queue.Queue()  # (path_str, box_xy, info_or_None, error_or_None) --
                                                 # see _calc_crop_z_from_xy
        self.diameter_px_check_queue = queue.Queue()  # (path_str, diameter_um, info_or_None,
                                                        # error_or_None) -- see _check_diameter_px
        self.watch_stop_event = threading.Event()
        self.convert_stop_event = threading.Event()
        self.watch_thread = None
        self.watch_trigger_now_event = threading.Event()  # set by the "Check now" button
        self.next_scan_at = None  # epoch seconds of the next scheduled scan; None = not
                                   # watching, or a scan is running right now
        self._mastodon_procs = set()          # currently-running Fiji/Mastodon subprocess(es)
        self._mastodon_stop_requested = set()  # subset of the above killed via Stop/Stop Tracking
        # xml_paths (as str) currently mid-tracking, checked/held by
        # _track_with_mastodon itself -- shared across BOTH the watch-loop's
        # own per-session tracking_inflight guard (_submit_tracking) and the
        # "Run Mastodon Now" button, so the two can never open two Fiji
        # instances on the same .mastodon project at once, regardless of
        # which one got there first.
        self._mastodon_active_xml_paths = set()
        self._mastodon_active_xml_paths_lock = threading.Lock()
        self._mastodon_proc_lock = threading.Lock()
        self._mastodon_max_reached_notified = set()  # xml paths already logged about hitting the cap
        # Set by _kill_active_tracking_processes (Stop Tracking / Stop) so a
        # "Run Mastodon Now" batch pass (see _run_mastodon_now_all_thread)
        # stops moving on to its next queued file once the user asks it to
        # stop -- killing the CURRENT file's Fiji process alone (via
        # _mastodon_stop_requested below) would otherwise still let the loop
        # pick up the next one right after.
        self._mastodon_run_now_all_stop_event = threading.Event()
        self._crop_inflight = set()  # xml_path strings with a longest-track crop running now --
        self._crop_inflight_lock = threading.Lock()  # crop now starts as soon as a tracking
                                                       # pass's completion line is seen (see
                                                       # _maybe_trigger_crop), decoupled from that
                                                       # pass's own lifecycle, so a fast-scanning
                                                       # watch session could otherwise start a
                                                       # second crop for the same target while an
                                                       # earlier one is still writing
        self._crop_progress_lock = threading.Lock()
        self._crop_progress_tasks = {}  # task id -> [done, total] -- one entry per currently-
                                         # running crop; see _make_crop_progress_callback /
                                         # _update_crop_progress_ui, which sum across all of
                                         # them so multiple concurrent crops (e.g. from a
                                         # parallel "Run Mastodon Now (all)" batch) show combined
                                         # progress on the one shared bar rather than fighting
                                         # over it.
        self._convert_progress_lock = threading.Lock()
        self._convert_progress_tasks = {}  # thread ident -> [done, total] -- same idea as the
                                            # crop progress above, but keyed by thread rather than
                                            # a dedicated task id: each concurrently-converting
                                            # file already runs on its own thread (see
                                            # TextRedirector/_convert_progress_hook), so a
                                            # thread's identity IS that file's task identity for
                                            # as long as it's converting.
        self.busy = False          # a single-file conversion is running
        self.processed_files = set()
        self.last_seen_sizes = {}  # path -> size observed on the previous scan
        self._detect_generation = 0  # bumped on each new detection; guards against stale results

        # Per-file state for the input queue, keyed by path string:
        self.file_check_vars = {}     # path -> tk.BooleanVar (ticked = included in convert/remove)
        self.file_calibration = {}    # path -> (pixel_size_found, ambiguous_unit, vx, vy, vz)
        self.file_pixel_override = {}  # path -> (vx, vy, vz) manually set via "Set Pixel Size..."
        self.file_timepoints_override = {}  # path -> timepoints spec string, via "Set Timepoints..."
        self.file_roi_override = {}  # path -> {'x': (s,e)|None, 'y': ..., 'z': ...}, via "Set Crop..."
        self.file_status_widgets = {}  # path -> (tk.StringVar, ttk.Label) for the "no pixel-size!" tag
        self.file_size = {}             # path -> total size in bytes (recursive for a Luxendo folder)
        self.file_size_widgets = {}     # path -> (tk.StringVar, ttk.Label) for the size shown on the right
        self.file_finished = set()      # paths that finished converting successfully (this session)
        self.file_del_widgets = {}      # path -> the row's delete/finished icon label
        self._calib_combo_paths = []    # Calibration & ROI tab's file-picker dropdown, in display order

        self._app_settings = _load_app_settings()

        self._build_ui()
        self.after(150, self._poll_log_queue)
        self.after(150, self._poll_detection_queue)
        self.after(150, self._poll_crop_z_calc_queue)
        self.after(150, self._poll_diameter_px_check_queue)
        self.after(200, self._poll_calib_scan_queue)
        self.after(500, self._update_next_scan_label)
        self.protocol("WM_DELETE_WINDOW", self._on_close)

    # ---------------------------------------------------------------- UI --
    def _build_ui(self):
        pad = {'padx': 6, 'pady': 4}

        # A vertical PanedWindow (instead of two plain .pack()'d widgets)
        # guarantees the log panel always keeps a real, visible minimum
        # height -- with plain pack(), two expand=True widgets stacked
        # vertically just squeeze whichever was packed second once the
        # window gets tall enough content, which is exactly what was
        # cutting the log off. The sash is user-draggable too. This needs
        # the classic tk.PanedWindow, not ttk.PanedWindow -- ttk's version
        # only supports a relative '-weight' per pane, not a real minsize.
        paned = tk.PanedWindow(self, orient='vertical', sashwidth=4, sashrelief='flat',
                                showhandle=False)
        paned.pack(fill='both', expand=True, padx=8, pady=8)

        nb_frame = ttk.Frame(paned)
        bottom = ttk.Frame(paned)
        paned.add(nb_frame, minsize=300, height=530, stretch='always')
        paned.add(bottom, minsize=170, height=190, stretch='always')

        nb = ttk.Notebook(nb_frame)
        nb.pack(fill='both', expand=True)
        self.notebook = nb

        input_tab = ttk.Frame(nb)
        watch_tab = ttk.Frame(nb)
        calib_tab = ttk.Frame(nb)
        mastodon_tab = ttk.Frame(nb)
        advanced_tab = ttk.Frame(nb)
        nb.add(input_tab, text="1. Input / Output")
        nb.add(calib_tab, text="2. Calibration & ROI")
        nb.add(watch_tab, text="3. Watch Folder")
        nb.add(mastodon_tab, text="4. Mastodon Tracking")
        nb.add(advanced_tab, text="5. Advanced")
        self.input_tab = input_tab
        self.watch_tab = watch_tab
        self.mastodon_tab = mastodon_tab

        self._build_input_tab(input_tab, pad)
        self._build_watch_tab(watch_tab, pad)
        self._build_calib_tab(calib_tab, pad)
        self._build_mastodon_tab(mastodon_tab, pad)
        self._build_advanced_tab(advanced_tab, pad)
        self._build_bottom_bar(bottom)

        nb.bind("<<NotebookTabChanged>>", self._on_tab_changed)
        self._on_tab_changed()

    def _help_button(self, parent, text):
        """A small '?' button that logs `text` to the console at the bottom
        (crimson, prefixed "HELP >", with a "====...====" separator line
        above it and one blank line above that -- to visually set it apart
        from whatever came before, output or another help block) when
        clicked, instead of opening a popup that has to be closed. Used
        instead of writing a long explanation out inline, to keep settings
        tabs compact. Returns the button (caller places it)."""
        def show():
            self._log("")
            self._log("=" * 60, tag='log_help')
            self._log(f"HELP > {text}", tag='log_help')
        btn = tk.Button(parent, text="?", width=2, relief='raised', command=show)
        return btn

    def _build_input_tab(self, tab, pad):
        tab.columnconfigure(1, weight=1)
        self.mode = tk.StringVar(value="file")

        self.input_queue = []  # list of str paths -- files and/or Luxendo folders queued for conversion
        self._input_queue_keys = set()  # normalized (case/slash-insensitive) keys, for dedup

        ttk.Label(tab, text="Files/folders to convert (tick to include):").grid(
            row=0, column=0, sticky='nw', **pad)
        queue_frame = ttk.Frame(tab)
        queue_frame.grid(row=0, column=1, columnspan=2, sticky='ew', **pad)
        _QUEUE_BG = "#ffffff"  # white background for the file list
        style = ttk.Style()
        style.configure("Queue.TFrame", background=_QUEUE_BG)
        style.configure("Queue.TCheckbutton", background=_QUEUE_BG)
        style.configure("Queue.TLabel", background=_QUEUE_BG)
        # A horizontal scrollbar so a long filename is reachable rather than
        # silently clipped -- pack it first so it claims a full-width strip
        # at the bottom before the canvas/vertical-scrollbar take the rest.
        queue_hscroll = ttk.Scrollbar(queue_frame, orient='horizontal')
        queue_hscroll.pack(side='bottom', fill='x')
        self.queue_canvas = tk.Canvas(queue_frame, width=613, height=214,
                                       background=_QUEUE_BG, highlightthickness=0)
        self.queue_canvas.pack(side='left', fill='both', expand=True)
        queue_scroll = ttk.Scrollbar(queue_frame, orient='vertical', command=self.queue_canvas.yview)
        queue_scroll.pack(side='right', fill='y')
        self.queue_canvas.configure(yscrollcommand=queue_scroll.set, xscrollcommand=queue_hscroll.set)
        queue_hscroll.configure(command=self.queue_canvas.xview)
        self.queue_inner = ttk.Frame(self.queue_canvas, style="Queue.TFrame")
        self._queue_inner_window = self.queue_canvas.create_window(
            (0, 0), window=self.queue_inner, anchor='nw')

        def _sync_queue_canvas_width():
            # Content is never squeezed narrower than its natural width (so a
            # long filename stays fully readable and reachable by scrolling
            # right) but still stretches to fill the visible canvas when it's
            # narrower than that, so short rows still look right-aligned.
            canvas_w = self.queue_canvas.winfo_width()
            content_w = self.queue_inner.winfo_reqwidth()
            self.queue_canvas.itemconfigure(self._queue_inner_window, width=max(canvas_w, content_w))
            self.queue_canvas.configure(scrollregion=self.queue_canvas.bbox('all'))

        def _on_inner_configure(event):
            _sync_queue_canvas_width()
        self.queue_inner.bind('<Configure>', _on_inner_configure)

        def _on_canvas_configure(event):
            _sync_queue_canvas_width()
        self.queue_canvas.bind('<Configure>', _on_canvas_configure)

        queue_btn_frame = ttk.Frame(tab)
        queue_btn_frame.grid(row=1, column=1, columnspan=2, sticky='w', **pad)
        self.add_files_btn = ttk.Button(queue_btn_frame, text="Add Files...", command=self._add_files)
        self.add_files_btn.pack(side='left', padx=(0, 4))
        self.add_folder_btn = ttk.Button(queue_btn_frame, text="Add Folder...", command=self._add_folder)
        self.add_folder_btn.pack(side='left', padx=4)
        self.tick_all_btn = ttk.Button(queue_btn_frame, text="Tick All", command=self._tick_all_inputs)
        self.tick_all_btn.pack(side='left', padx=4)
        self.untick_all_btn = ttk.Button(queue_btn_frame, text="Untick All", command=self._untick_all_inputs)
        self.untick_all_btn.pack(side='left', padx=4)
        self.remove_selected_btn = ttk.Button(queue_btn_frame, text="Remove Ticked",
                                               command=self._remove_selected_inputs)
        self.remove_selected_btn.pack(side='left', padx=4)
        self.clear_queue_btn = ttk.Button(queue_btn_frame, text="Clear All", command=self._clear_input_queue)
        self.clear_queue_btn.pack(side='left', padx=4)
        self._help_button(queue_btn_frame,
                          "\"Add Folder...\" recognizes two kinds of growing dataset, instead of "
                          "just looking for loose files:\n\n"
                          "\u2022 Luxendo folder -- contains 'raw/' (or is 'raw' itself), with "
                          "'stack_..._channel_..._obj_...' subfolders.\n\n"
                          "\u2022 Numbered-ND2 series -- files named Time#####_<series>_Seq####.nd2 "
                          "(_Seq#### is optional). Files sharing the same <series> name are one "
                          "series; Time##### is its timepoint.\n"
                          "e.g. Time00000_PointA_Seq0000.nd2 + Time00001_PointA_Seq0004.nd2 -> "
                          "timepoints 0 and 1 of \"PointA\".\n\n"
                          "Each session/series gets its own queue entry and output. Re-running "
                          "Convert only adds new timepoints, never redoes old ones.\n\n"
                          "For continuous, unattended conversion, use Watch Folder's live-append "
                          "mode instead.").pack(side='left', padx=(6, 0))

        queue_btn_frame2 = ttk.Frame(tab)
        queue_btn_frame2.grid(row=2, column=1, columnspan=2, sticky='w', **pad)
        self.read_metadata_btn1 = ttk.Button(queue_btn_frame2, text="Read Metadata (first ticked)",
                                              command=self._detect_calibration)
        self.read_metadata_btn1.pack(side='left', padx=(0, 4))
        self.set_pixel_size_btn = ttk.Button(queue_btn_frame2, text="Set Pixel Size for Ticked File(s)...",
                                              command=self._open_set_pixel_size_dialog)
        self.set_pixel_size_btn.pack(side='left', padx=4)
        self.set_timepoints_btn = ttk.Button(queue_btn_frame2, text="Set Timepoints for Ticked File(s)...",
                                              command=self._open_set_timepoints_dialog)
        self.set_timepoints_btn.pack(side='left', padx=4)
        self.set_roi_btn = ttk.Button(queue_btn_frame2, text="Set Crop for Ticked File(s)...",
                                       command=self._open_set_roi_dialog)
        self.set_roi_btn.pack(side='left', padx=4)

        ttk.Separator(tab, orient='horizontal').grid(row=3, column=0, columnspan=3, sticky='ew', pady=10)

        ttk.Label(tab, text="Output directory (blank = same folder as input):").grid(
            row=4, column=0, sticky='w', **pad)
        self.output_dir_var = tk.StringVar()
        output_dir_frame = ttk.Frame(tab)
        output_dir_frame.grid(row=4, column=1, columnspan=2, sticky='ew', **pad)
        ttk.Entry(output_dir_frame, textvariable=self.output_dir_var).pack(side='left', fill='x', expand=True)
        ttk.Button(output_dir_frame, text="Browse...", command=self._browse_output_dir).pack(
            side='left', padx=(4, 0))

        ttk.Label(tab, text="Parallel worker processes:").grid(row=5, column=0, sticky='e', **pad)
        workers_frame = ttk.Frame(tab)
        workers_frame.grid(row=5, column=1, sticky='w', **pad)
        _saved_workers = self._app_settings.get("workers")
        if _saved_workers:
            # A value saved before _MAX_WORKERS existed (or saved on a
            # different OS) could sit above today's platform cap -- the
            # Spinbox's own to= only blocks the up/down arrows, not a
            # StringVar set directly like this, so clamp explicitly.
            try:
                _saved_workers = str(min(int(_saved_workers), _MAX_WORKERS))
            except ValueError:
                _saved_workers = None
        self.workers_var = tk.StringVar(value=_saved_workers if _saved_workers else "1")
        ttk.Spinbox(workers_frame, from_=1, to=_MAX_WORKERS, textvariable=self.workers_var, width=6).pack(side='left')
        self._help_button(workers_frame, "Uses multiple CPU cores to convert a file's views "
                          "(tiles/channels/timepoints) in parallel. 1 = sequential.").pack(
            side='left', padx=(6, 0))
        self.workers_remember_var = tk.BooleanVar(value=_saved_workers is not None)
        ttk.Checkbutton(workers_frame, text="Remember", variable=self.workers_remember_var,
                        command=self._save_workers_setting).pack(side='left', padx=(10, 0))
        self.workers_var.trace_add("write", self._save_workers_setting)

        self.subfolder_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(tab, text="Put each conversion in its own subfolder",
                        variable=self.subfolder_var).grid(row=6, column=1, sticky='w', **pad)
        ttk.Label(tab, text="(named after the file; each subfolder holds that file's "
                            ".ome.zarr and .xml)", foreground="#555").grid(
            row=7, column=1, columnspan=2, sticky='w', **pad)

        ttk.Separator(tab, orient='horizontal').grid(row=8, column=0, columnspan=3, sticky='ew', pady=10)
        downsample_header_frame = ttk.Frame(tab)
        downsample_header_frame.grid(row=9, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(downsample_header_frame, text="XY downsampling during conversion:").pack(side='left')
        _saved_downsample = self._app_settings.get("downsample", {})
        self.downsample_remember_var = tk.BooleanVar(value=bool(_saved_downsample))
        ttk.Checkbutton(downsample_header_frame, text="Remember",
                        variable=self.downsample_remember_var,
                        command=self._save_downsample_setting).pack(side='left', padx=(10, 0))

        downsample_frame = ttk.Frame(tab)
        downsample_frame.grid(row=10, column=0, columnspan=3, sticky='w', **pad)
        self.downsample_preset_var = tk.StringVar(value=_saved_downsample.get("preset", "1x (none)"))
        downsample_presets = ["1x (none)", "2x", "4x", "6x", "8x", "Custom..."]
        downsample_combo = ttk.Combobox(downsample_frame, textvariable=self.downsample_preset_var,
                                         values=downsample_presets, width=10, state="readonly")
        downsample_combo.pack(side='left')
        ttk.Label(downsample_frame, text="Custom factor:").pack(side='left', padx=(10, 0))
        self.downsample_custom_var = tk.StringVar(value=_saved_downsample.get("custom_factor", ""))
        self.downsample_custom_entry = ttk.Entry(downsample_frame, textvariable=self.downsample_custom_var,
                                                  width=8, state="disabled")
        self.downsample_custom_entry.pack(side='left', padx=(4, 0))

        def _on_downsample_preset_change(*_args):
            state = "normal" if self.downsample_preset_var.get() == "Custom..." else "disabled"
            self.downsample_custom_entry.configure(state=state)
        self.downsample_preset_var.trace_add("write", _on_downsample_preset_change)

        self._help_button(downsample_frame,
                          "Reduces each view's X/Y resolution before writing (Z is untouched).\n\n"
                          "Useful to shrink dataset size or speed up downstream steps (e.g. "
                          "Mastodon tracking) when full resolution isn't needed.\n\n"
                          "Pixel size is scaled up to match, so physical calibration (distances "
                          "in \u00b5m) stays correct.\n\n"
                          "2x/4x/6x/8x need no extra package. A custom, non-whole-number factor "
                          "(e.g. 6.25) needs 'scipy' (pip install scipy).").pack(
            side='left', padx=(6, 0))

        self.isotropic_var = tk.BooleanVar(value=_saved_downsample.get("isotropic", False))
        ttk.Checkbutton(downsample_frame, text="Make isotropic (resample Z to match X/Y)",
                        variable=self.isotropic_var).pack(side='left', padx=(16, 0))
        self._help_button(downsample_frame,
                          "Resamples Z so the written voxels are cubic -- Z spacing ends up "
                          "matching whatever the final X/Y pixel size is (i.e. after the XY "
                          "downsampling to the left, if any is set).\n\n"
                          "Combines with XY downsampling rather than one overriding the other: "
                          "e.g. 2x downsampling + isotropic first halves X/Y resolution, then "
                          "resamples Z to match that new, coarser X/Y pixel size -- not the "
                          "original one.\n\n"
                          "If Z's native spacing is coarser than the target (the common case), "
                          "this interpolates additional Z slices -- it doesn't add real "
                          "information, just matches the geometry for isotropic viewing/"
                          "segmentation. If Z is already finer than the target, it bins Z down "
                          "instead (same antialiasing approach as a custom XY factor).\n\n"
                          "Needs 'scipy' (pip install scipy).").pack(side='left', padx=(6, 0))

        split_frame = ttk.Frame(tab)
        split_frame.grid(row=11, column=0, columnspan=3, sticky='w', **pad)
        self.split_tiles_var = tk.BooleanVar(value=_saved_downsample.get("split_tiles", False))
        ttk.Checkbutton(split_frame, text="Write each tile / position as a separate dataset",
                        variable=self.split_tiles_var).pack(side='left')
        self._help_button(split_frame,
                          "Off (default): all tiles of a file/folder -- CZI scenes/mosaic tiles, "
                          "ND2 stage positions, Luxendo stacks, OME companion 'Position N' "
                          "folders -- go into ONE combined .ome.zarr/.xml, so BigStitcher can "
                          "stitch them.\n\n"
                          "On: every tile gets its OWN .ome.zarr/.xml, named "
                          "<name>_<tile> (e.g. _pos1, _pos2 or _stack0, _tile3), next to where "
                          "the combined output would have gone, plus a small <name>.tiles.json "
                          "listing them. Each keeps its own physical stage position, but tiles "
                          "can no longer be registered/fused against each other -- use this for "
                          "independent positions (e.g. separate embryos), not for overlapping "
                          "tiles meant to be stitched.\n\n"
                          "Mastodon tracking (if enabled) then runs once per tile, each with its "
                          "own .mastodon project.").pack(side='left', padx=(6, 0))

        for _v in (self.downsample_preset_var, self.downsample_custom_var, self.isotropic_var,
                   self.split_tiles_var):
            _v.trace_add("write", self._save_downsample_setting)

    def _save_downsample_setting(self, *_args):
        if self.downsample_remember_var.get():
            self._app_settings["downsample"] = {
                "preset": self.downsample_preset_var.get(),
                "custom_factor": self.downsample_custom_var.get(),
                "isotropic": self.isotropic_var.get(),
                "split_tiles": self.split_tiles_var.get(),
            }
        else:
            self._app_settings.pop("downsample", None)
        _save_app_settings(self._app_settings)

    def _build_watch_tab(self, tab, pad):
        """Watch-folder settings, split out into their own tab so they're
        fully out of the way while doing a plain file-list conversion (and
        vice versa) -- previously both lived stacked in one tab, which is
        what made that tab (and the window) so tall the log got squeezed."""
        tab.columnconfigure(1, weight=1)

        _saved_watch = self._app_settings.get("watch_settings", {})
        watch_remember_frame = ttk.Frame(tab)
        watch_remember_frame.grid(row=0, column=0, columnspan=3, sticky='w', **pad)
        self.watch_settings_remember_var = tk.BooleanVar(value=bool(_saved_watch))
        ttk.Checkbutton(watch_remember_frame, text="Remember these watch-folder settings",
                        variable=self.watch_settings_remember_var,
                        command=self._save_watch_settings).pack(side='left')
        self._help_button(watch_remember_frame,
                          "Covers everything below except the folder path itself (that's tied "
                          "to whatever you're watching right now, so it's never remembered): "
                          "the resave/live-append/completion-marker checkboxes, the check-"
                          "interval and completed-file-check timings, and \"Max files converting "
                          "at once\". \"Parallel worker processes\" has its own separate Remember "
                          "checkbox on the Input/Output tab -- it's shared between both "
                          "tabs.").pack(side='left', padx=(6, 0))

        ttk.Label(tab, text="Folder to watch:").grid(row=1, column=0, sticky='w', **pad)
        watch_folder_frame = ttk.Frame(tab)
        watch_folder_frame.grid(row=1, column=1, columnspan=2, sticky='ew', **pad)
        self.input_folder_var = tk.StringVar()
        self.input_folder_entry = ttk.Entry(watch_folder_frame, textvariable=self.input_folder_var)
        self.input_folder_entry.pack(side='left', fill='x', expand=True)
        self.browse_folder_btn = ttk.Button(watch_folder_frame, text="Browse...", command=self._browse_folder)
        self.browse_folder_btn.pack(side='left', padx=(4, 0))

        self.watch_enabled_var = tk.BooleanVar(value=_saved_watch.get("enabled", True))
        self.watch_check = ttk.Checkbutton(
            tab, text="Automatically resave new files found in this folder",
            variable=self.watch_enabled_var)
        self.watch_check.grid(row=2, column=1, sticky='w', **pad)

        live_append_frame = ttk.Frame(tab)
        live_append_frame.grid(row=3, column=1, sticky='w', **pad)
        self.live_append_var = tk.BooleanVar(value=_saved_watch.get("live_append", False))
        ttk.Checkbutton(live_append_frame, text="Live-append mode (for growing Luxendo or "
                                                 "numbered-ND2-series datasets)",
                        variable=self.live_append_var).pack(side='left')
        self._help_button(live_append_frame,
                          "Keep converting new timepoints into the same .ome.zarr/.xml as they "
                          "appear, instead of waiting for the dataset to stop growing and "
                          "instead of ever treating a folder as \"done\". Covers two kinds of "
                          "growing dataset, found either directly in the watched folder or one "
                          "level down in its subfolders: a Luxendo acquisition folder, and a "
                          "numbered-ND2-series folder (files named "
                          "Time#####_<series>[_Seq####].nd2 -- see the \"?\" next to \"Add "
                          "Folder...\" on the Input/Output tab for the naming details). A folder "
                          "with several such series is watched as that many separate, "
                          "independent growing datasets.").pack(side='left', padx=(6, 0))

        nd2_marker_frame = ttk.Frame(tab)
        nd2_marker_frame.grid(row=4, column=1, sticky='w', **pad)
        self.nd2_completion_marker_var = tk.BooleanVar(
            value=_saved_watch.get("nd2_completion_marker", True))
        ttk.Checkbutton(nd2_marker_frame, text="Require a completion-marker .txt file for "
                                                "numbered-ND2-series timepoints",
                        variable=self.nd2_completion_marker_var).pack(side='left')
        self._help_button(nd2_marker_frame,
                          "Some ND2 acquisition tools pre-allocate each Time#####_....nd2 file "
                          "at its final size immediately, so the file existing (or even its size "
                          "being stable) doesn't reliably mean that timepoint has actually "
                          "finished being written across every position.\n\n"
                          "Ticked (the default): a timepoint only counts as available once a "
                          "matching marker file -- \"{t:05d}.txt\", e.g. 00000.txt for timepoint "
                          "0 -- exists in the PARENT of the watched folder. Untick this if your "
                          "acquisition software doesn't write these, to fall back to just "
                          "checking whether the .nd2 file(s) exist.\n\n"
                          "Doesn't apply to Luxendo or plain .czi/.tif/.tiff input.").pack(
            side='left', padx=(6, 0))

        ttk.Label(tab, text="Check for new files every:").grid(row=5, column=0, sticky='w', **pad)
        interval_frame = ttk.Frame(tab)
        interval_frame.grid(row=5, column=1, sticky='w', **pad)
        self.interval_var = tk.StringVar(value=_saved_watch.get("interval", "5"))
        self.interval_spin = ttk.Spinbox(interval_frame, from_=1, to=86400,
                                          textvariable=self.interval_var, width=6)
        self.interval_spin.pack(side='left')
        self.interval_unit_var = tk.StringVar(value=_saved_watch.get("interval_unit", "minutes"))
        ttk.Combobox(interval_frame, textvariable=self.interval_unit_var, values=["seconds", "minutes"],
                     width=8, state="readonly").pack(side='left', padx=(4, 0))

        ttk.Label(tab, text="Check for completed files every:").grid(
            row=6, column=0, sticky='w', **pad)
        quiet_frame = ttk.Frame(tab)
        quiet_frame.grid(row=6, column=1, sticky='w', **pad)
        self.quiet_period_var = tk.StringVar(
            value=_saved_watch.get("quiet_period", str(DEFAULT_QUIET_PERIOD_SECONDS)))
        self.quiet_period_spin = ttk.Spinbox(quiet_frame, from_=0, to=86400,
                                              textvariable=self.quiet_period_var, width=6)
        self.quiet_period_spin.pack(side='left')
        self.quiet_period_unit_var = tk.StringVar(
            value=_saved_watch.get("quiet_period_unit", "seconds"))
        ttk.Combobox(quiet_frame, textvariable=self.quiet_period_unit_var, values=["seconds", "minutes"],
                     width=8, state="readonly").pack(side='left', padx=(4, 0))
        self._help_button(quiet_frame,
                          "Safeguard against files still being copied/transformed upstream. In "
                          "live-append mode, this applies to each new timepoint, not the whole "
                          "dataset.").pack(side='left', padx=(6, 0))

        ttk.Label(tab, text="Max files converting at once:").grid(row=7, column=0, sticky='w', **pad)
        max_concurrent_frame = ttk.Frame(tab)
        max_concurrent_frame.grid(row=7, column=1, sticky='w', **pad)
        self.max_concurrent_files_var = tk.StringVar(
            value=_saved_watch.get("max_concurrent_files", "1"))
        ttk.Spinbox(max_concurrent_frame, from_=1, to=64,
                    textvariable=self.max_concurrent_files_var, width=6).pack(side='left')
        self._help_button(max_concurrent_frame,
                          "Each file also uses up to \"Workers\" processes below. Keep the total "
                          "within what your machine or cluster actually has. Leave at 1 for one "
                          "file at a time.").pack(side='left', padx=(6, 0))

        ttk.Label(tab, text="Parallel worker processes:").grid(row=8, column=0, sticky='w', **pad)
        watch_workers_frame = ttk.Frame(tab)
        watch_workers_frame.grid(row=8, column=1, sticky='w', **pad)
        # Same self.workers_var as the Input/Output tab -- one shared setting,
        # just also reachable from here since it's so relevant to this tab.
        ttk.Spinbox(watch_workers_frame, from_=1, to=_MAX_WORKERS, textvariable=self.workers_var, width=6).pack(side='left')
        self._help_button(watch_workers_frame, "Uses multiple CPU cores per file. 1 = sequential. "
                          "Same setting as on the \"1. Input / Output\" tab.").pack(side='left', padx=(6, 0))

        ttk.Label(tab, text="Output directory and subfolder options are on the "
                            "\"1. Input / Output\" tab, and apply here too.",
                  foreground="#555").grid(row=9, column=0, columnspan=3, sticky='w', **pad)

        for _v in (self.watch_enabled_var, self.live_append_var, self.nd2_completion_marker_var,
                   self.interval_var, self.interval_unit_var, self.quiet_period_var,
                   self.quiet_period_unit_var, self.max_concurrent_files_var):
            _v.trace_add("write", self._save_watch_settings)

    def _save_watch_settings(self, *_args):
        if self.watch_settings_remember_var.get():
            self._app_settings["watch_settings"] = {
                "enabled": self.watch_enabled_var.get(),
                "live_append": self.live_append_var.get(),
                "nd2_completion_marker": self.nd2_completion_marker_var.get(),
                "interval": self.interval_var.get(),
                "interval_unit": self.interval_unit_var.get(),
                "quiet_period": self.quiet_period_var.get(),
                "quiet_period_unit": self.quiet_period_unit_var.get(),
                "max_concurrent_files": self.max_concurrent_files_var.get(),
            }
        else:
            self._app_settings.pop("watch_settings", None)
        _save_app_settings(self._app_settings)

    # --------------------------------------------------------- input queue --
    def _refresh_input_listbox(self):
        """Rebuild the checkbox rows in the input queue from self.input_queue.
        Ticked state, calibration status, and manual pixel-size overrides all
        persist across a refresh (they're keyed by path string, not by row)."""
        for child in self.queue_inner.winfo_children():
            child.destroy()
        for idx, p in enumerate(self.input_queue):
            var = self.file_check_vars.setdefault(p, tk.BooleanVar(value=True))
            row = ttk.Frame(self.queue_inner, style="Queue.TFrame")
            row.grid(row=idx, column=0, sticky='ew')
            del_lbl = tk.Label(row, fg="#b0413e", bg="#ffffff",
                                cursor="hand2", font=("TkDefaultFont", 9))
            del_lbl.pack(side='left', padx=(2, 6))
            del_lbl.bind("<Button-1>", lambda event, path=p: self._remove_single_input(path))
            self.file_del_widgets[p] = del_lbl
            self._update_row_finished_icon(p)
            cb = ttk.Checkbutton(row, variable=var, style="Queue.TCheckbutton")
            cb.pack(side='left')
            size_var = tk.StringVar()
            size_lbl = ttk.Label(row, textvariable=size_var, style="Queue.TLabel",
                                  foreground="#777", width=8, anchor='e')
            size_lbl.pack(side='left', padx=(4, 8))
            self.file_size_widgets[p] = (size_var, size_lbl)
            self._update_row_size(p)
            name_lbl = ttk.Label(row, text=_decode_queue_entry(p).name, style="Queue.TLabel", cursor="hand2")
            name_lbl.pack(side='left')
            name_lbl.bind("<Button-1>", lambda event, v=var: v.set(not v.get()))
            status_var = tk.StringVar()
            status_lbl = ttk.Label(row, textvariable=status_var, style="Queue.TLabel")
            status_lbl.pack(side='left', padx=(8, 0))
            self.file_status_widgets[p] = (status_var, status_lbl)
            self._update_row_status(p)
        self.queue_canvas.configure(scrollregion=self.queue_canvas.bbox('all'))
        self._refresh_calib_file_combo()

    def _refresh_calib_file_combo(self):
        """Keeps the Calibration & ROI tab's file-picker dropdown, and the
        Mastodon crop tab's "Z (voxels)" file-picker dropdown, in sync with
        the Input/Output queue -- called every time that queue changes."""
        self._calib_combo_paths = list(self.input_queue)
        display = [_decode_queue_entry(p).name for p in self._calib_combo_paths]
        self.calib_file_combo['values'] = display
        if self.calib_file_var.get() not in display:
            self.calib_file_var.set(display[0] if display else "")
        self.crop_z_file_combo['values'] = display
        if self.crop_z_file_var.get() not in display:
            self.crop_z_file_var.set(display[0] if display else "")

    def _selected_crop_z_path(self):
        """The queue entry (path string) currently picked in the crop tab's
        Z-voxels file-picker dropdown, or None if nothing valid is picked.
        Same lookup as _selected_calib_path -- both dropdowns share the
        same underlying list (_calib_combo_paths)."""
        display = self.crop_z_file_var.get()
        values = list(self.crop_z_file_combo['values'])
        if display and display in values:
            idx = values.index(display)
            if idx < len(self._calib_combo_paths):
                return self._calib_combo_paths[idx]
        return None

    def _selected_calib_path(self):
        """The queue entry (path string) currently picked in that dropdown,
        or None if nothing valid is picked."""
        display = self.calib_file_var.get()
        values = list(self.calib_file_combo['values'])
        if display and display in values:
            idx = values.index(display)
            if idx < len(self._calib_combo_paths):
                return self._calib_combo_paths[idx]
        return None

    def _update_row_size(self, p):
        widgets = self.file_size_widgets.get(p)
        if not widgets:
            return
        size_var, _size_lbl = widgets
        size_bytes = self.file_size.get(p)
        size_var.set(self._format_size(size_bytes) if size_bytes is not None else "...")

    def _update_row_finished_icon(self, p):
        lbl = self.file_del_widgets.get(p)
        if not lbl:
            return
        if p in self.file_finished:
            lbl.configure(text="\u2713", fg="#2e7d32")  # green check -- click still removes it
        else:
            lbl.configure(text="\u2715", fg="#b0413e")  # red x

    def _mark_file_finished(self, path_str):
        self.file_finished.add(path_str)
        self._update_row_finished_icon(path_str)

    def _mark_file_unfinished(self, path_str):
        self.file_finished.discard(path_str)
        self._update_row_finished_icon(path_str)

    def _remove_single_input(self, path):
        """Removes just this one file/folder from the queue -- the little
        'x' next to each row, for quicker one-off removal than ticking just
        that one file and hitting 'Remove Ticked'."""
        if path not in self.input_queue:
            return
        self.input_queue.remove(path)
        self._input_queue_keys.discard(self._dedupe_key(path))
        self.file_check_vars.pop(path, None)
        self.file_calibration.pop(path, None)
        self.file_pixel_override.pop(path, None)
        self.file_timepoints_override.pop(path, None)
        self.file_roi_override.pop(path, None)
        self.file_status_widgets.pop(path, None)
        self.file_size.pop(path, None)
        self.file_size_widgets.pop(path, None)
        self.file_finished.discard(path)
        self.file_del_widgets.pop(path, None)
        self._refresh_input_listbox()

    def _ticked_inputs(self):
        """Paths currently ticked, in queue order."""
        return [p for p in self.input_queue if self.file_check_vars.get(p, tk.BooleanVar(value=True)).get()]

    def _tick_all_inputs(self):
        for p in self.input_queue:
            self.file_check_vars.setdefault(p, tk.BooleanVar(value=True)).set(True)
        self._log(f"Ticked all {len(self.input_queue)} file(s).")

    def _untick_all_inputs(self):
        for p in self.input_queue:
            self.file_check_vars.setdefault(p, tk.BooleanVar(value=True)).set(False)
        self._log(f"Unticked all {len(self.input_queue)} file(s).")

    def _status_text_for(self, p):
        base = self._pixel_status_text_for(p)
        roi = self.file_roi_override.get(p)
        if roi:
            parts = [f"{ax.upper()} {r[0]:g}-{r[1]:g}" for ax, r in (('x', roi['x']), ('y', roi['y']),
                                                                        ('z', roi['z'])) if r]
            crop_note = ("crop (BigStitcher): " if roi.get("units") == "bigstitcher"
                         else "crop: ") + ", ".join(parts)
            return f"{base}  [{crop_note}]" if base else crop_note
        return base

    def _pixel_status_text_for(self, p):
        if p in self.file_pixel_override:
            return ""  # manually set -- any earlier "check pixel size" tag disappears
        calib = self.file_calibration.get(p)
        if calib is None:
            return "checking pixel size ..."
        found, ambiguous_unit = calib[0], calib[1]
        if not found:
            return "check pixel size (none found)"
        if ambiguous_unit:
            # A value was obtained, but only by converting from a unit other
            # than micrometers (mm/cm/inch/nm/...) -- worth a manual glance,
            # since that conversion is a common source of quiet off-by-1000
            # style errors.
            return "check pixel size (not in \u00b5m)"
        return ""

    def _update_row_status(self, p):
        widgets = self.file_status_widgets.get(p)
        if not widgets:
            return
        status_var, status_lbl = widgets
        text = self._status_text_for(p)
        status_var.set(text)
        if text.startswith("check pixel size"):
            status_lbl.configure(foreground="#c0392b")
        elif text.startswith("checking pixel size ..."):
            status_lbl.configure(foreground="#888888")
        else:
            status_lbl.configure(foreground="#2e7d32")

    @staticmethod
    def _dedupe_key(p):
        """Normalizes a path for duplicate detection: makes it absolute and
        case-folds it (a no-op on case-sensitive filesystems, but collapses
        e.g. 'D:\\Data\\x.tif' and 'd:/data/X.TIF' on Windows to the same
        key), without touching symlinks/network drives (no filesystem access)
        so this stays fast even for paths on slow network shares. For an
        encoded ND2-series entry, only the folder part is normalized this
        way -- the series name suffix is kept as-is so different series in
        the same folder still get distinct keys."""
        p = str(p)
        if _ND2_SERIES_QUEUE_SEP in p:
            folder_str, series = p.split(_ND2_SERIES_QUEUE_SEP, 1)
            return os.path.normcase(os.path.abspath(folder_str)) + _ND2_SERIES_QUEUE_SEP + series
        return os.path.normcase(os.path.abspath(p))

    def _add_paths_to_queue(self, paths):
        paths = list(paths)
        added = 0
        for p in paths:
            p = str(p)
            key = self._dedupe_key(p)
            if key not in self._input_queue_keys:
                self.input_queue.append(p)
                self._input_queue_keys.add(key)
                self.file_check_vars[p] = tk.BooleanVar(value=True)
                added += 1
                self._kick_calibration_scan(p)
        if added:
            self._refresh_input_listbox()
            dupes = len(paths) - added
            self._log(f"Added {added} file(s) to the queue."
                      + (f" ({dupes} already there.)" if dupes else ""))
        elif paths:
            self._log("No new files added -- already in the queue.")

    # ---------------------------------------------------- background calib scan --
    def _kick_calibration_scan(self, path_str):
        """Silently inspects a newly-queued file/folder on a background thread
        just to learn whether it has a usable pixel size (and whether that
        value had to be converted from a non-micrometer unit), so the queue
        can flag ones that need a look with 'check pixel size' -- without
        blocking the GUI or requiring the user to click 'Read Metadata' on
        every file."""
        threading.Thread(target=self._run_calib_scan_thread, args=(path_str,), daemon=True).start()

    def _run_calib_scan_thread(self, path_str):
        target = _decode_queue_entry(path_str)
        found, ambiguous, vx, vy, vz, err = True, False, None, None, None, None
        try:
            size_bytes, _mtime = _target_fingerprint(target)
        except OSError:
            size_bytes = None
        try:
            if isinstance(target, Nd2SeriesTarget):
                files = core.find_numbered_nd2_series(target.folder).get(target.series, {})
                if files:
                    nd2file = core.open_nd2(files[min(files)])
                    info = core.inspect_nd2(nd2file)
                else:
                    err = "no files found for this series"
            elif target.is_dir():
                if core._looks_like_luxendo_dir(target) or core._LUX_STACK_DIR_RE.match(target.name):
                    raw_dir = core.find_luxendo_raw_dir(target)
                    info, _setups = core.inspect_luxendo(raw_dir)
                elif core._looks_like_ome_companion_dir(target):
                    info, _runs = core.inspect_ome_companion(target)
                else:
                    err = "not a recognized Luxendo or OME companion dataset"
            elif target.suffix.lower() == ".czi":
                czi = core.open_czi(target)
                info = core.inspect_czi(czi)
            elif target.suffix.lower() == ".nd2":
                nd2file = core.open_nd2(target)
                info = core.inspect_nd2(nd2file)
            elif target.suffix.lower() in (".tif", ".tiff"):
                info, _tf, _series, _axes = core.inspect_tiff(target)
            else:
                err = "unsupported file type"
            if err is None:
                found = info.pixel_size_found
                ambiguous = info.pixel_size_ambiguous_unit
                vx, vy, vz = info.voxel_size_um
        except Exception as exc:
            err = str(exc)
        if err is not None:
            found = False
        self.calib_scan_queue.put((path_str, found, ambiguous, vx, vy, vz, err, size_bytes))

    @staticmethod
    def _format_size(num_bytes):
        """Human-readable size, e.g. 4.2 MB. Used next to each queued file."""
        if num_bytes is None:
            return ""
        size = float(num_bytes)
        for unit in ("B", "KB", "MB", "GB", "TB"):
            if size < 1024 or unit == "TB":
                return f"{size:.0f} {unit}" if unit == "B" else f"{size:.1f} {unit}"
            size /= 1024

    def _poll_calib_scan_queue(self):
        try:
            while True:
                path_str, found, ambiguous, vx, vy, vz, err, size_bytes = self.calib_scan_queue.get_nowait()
                if path_str in self.file_check_vars:  # ignore results for since-removed entries
                    self.file_calibration[path_str] = (found, ambiguous, vx, vy, vz)
                    self._update_row_status(path_str)
                    if size_bytes is not None:
                        self.file_size[path_str] = size_bytes
                        self._update_row_size(path_str)
        except queue.Empty:
            pass
        self.after(200, self._poll_calib_scan_queue)

    # ------------------------------------------------ set pixel size dialog --
    def _open_set_pixel_size_dialog(self):
        ticked = self._ticked_inputs()
        if not ticked:
            self._log_popup("No files ticked", "Tick at least one file in the list first.", kind='error')
            return
        dlg = tk.Toplevel(self)
        dlg.title("Set pixel size")
        dlg.resizable(False, False)
        dlg.transient(self)
        pad = {'padx': 6, 'pady': 4}

        if len(ticked) == 1:
            ttk.Label(dlg, text=f"Applying to: {Path(ticked[0]).name}").grid(
                row=0, column=0, columnspan=4, sticky='w', **pad)
        else:
            ttk.Label(dlg, text=f"Applying to {len(ticked)} ticked files.").grid(
                row=0, column=0, columnspan=4, sticky='w', **pad)

        x_var, y_var, z_var = tk.StringVar(), tk.StringVar(), tk.StringVar()
        # Auto-fill from the file's current pixel size (manual override if it
        # already has one, otherwise whatever was auto-detected) -- but only
        # when exactly one file is ticked; with several files that could have
        # different native calibrations, starting blank avoids silently
        # carrying over the wrong number.
        if len(ticked) == 1:
            p = ticked[0]
            cur = self.file_pixel_override.get(p)
            if cur is None:
                calib = self.file_calibration.get(p)
                if calib is not None and calib[2] is not None:
                    cur = (calib[2], calib[3], calib[4])
            if cur is not None:
                x_var.set(f"{cur[0]:g}")
                y_var.set(f"{cur[1]:g}")
                z_var.set(f"{cur[2]:g}")

        ttk.Label(dlg, text="X (um):").grid(row=1, column=0, sticky='e', **pad)
        ttk.Entry(dlg, textvariable=x_var, width=10).grid(row=1, column=1, sticky='w', **pad)
        ttk.Label(dlg, text="Y (um):").grid(row=1, column=2, sticky='e', **pad)
        ttk.Entry(dlg, textvariable=y_var, width=10).grid(row=1, column=3, sticky='w', **pad)
        ttk.Label(dlg, text="Z (um):").grid(row=2, column=0, sticky='e', **pad)
        ttk.Entry(dlg, textvariable=z_var, width=10).grid(row=2, column=1, sticky='w', **pad)

        def apply():
            try:
                vx, vy, vz = float(x_var.get()), float(y_var.get()), float(z_var.get())
            except ValueError:
                self._log("Set pixel size: failed -- X, Y, Z must be numeric.")
                self._log_popup("Invalid", "Enter numeric values for X, Y and Z.", kind='error')
                return
            for p in ticked:
                self.file_pixel_override[p] = (vx, vy, vz)
                self._update_row_status(p)
            self._log(f"Set pixel size for {len(ticked)} file(s): {vx:g} x {vy:g} x {vz:g} \u00b5m.")
            dlg.destroy()

        btn_row = ttk.Frame(dlg)
        btn_row.grid(row=3, column=0, columnspan=4, sticky='e', **pad)
        ttk.Button(btn_row, text="Apply", command=apply).pack(side='left', padx=4)
        ttk.Button(btn_row, text="Cancel", command=dlg.destroy).pack(side='left', padx=4)

    def _open_set_timepoints_dialog(self):
        """Same pattern as _open_set_pixel_size_dialog -- per-file override
        for which timepoints to resave, on top of the shared default from
        the Calibration & ROI tab."""
        ticked = self._ticked_inputs()
        if not ticked:
            self._log_popup("No files ticked", "Tick at least one file in the list first.", kind='error')
            return
        dlg = tk.Toplevel(self)
        dlg.title("Set timepoints to resave")
        dlg.resizable(False, False)
        dlg.transient(self)
        pad = {'padx': 6, 'pady': 4}

        if len(ticked) == 1:
            ttk.Label(dlg, text=f"Applying to: {_decode_queue_entry(ticked[0]).name}").grid(
                row=0, column=0, columnspan=2, sticky='w', **pad)
        else:
            ttk.Label(dlg, text=f"Applying to {len(ticked)} ticked files.").grid(
                row=0, column=0, columnspan=2, sticky='w', **pad)

        ttk.Label(dlg, text="Examples: '0-9'  '20-40:2'  '0-4,10,20-24'  (blank = "
                             "use the shared default from Calibration & ROI)").grid(
            row=1, column=0, columnspan=2, sticky='w', **pad)

        spec_var = tk.StringVar()
        # Same reasoning as the pixel-size dialog: only pre-fill from the
        # current value when exactly one file is ticked, so applying to
        # several at once starts from a clean blank rather than silently
        # carrying over a spec that may not even make sense for the others.
        if len(ticked) == 1:
            cur = self.file_timepoints_override.get(ticked[0])
            if cur is not None:
                spec_var.set(cur)
        ttk.Entry(dlg, textvariable=spec_var, width=34).grid(
            row=2, column=0, columnspan=2, sticky='w', **pad)

        def apply():
            spec = spec_var.get().strip()
            for p in ticked:
                if spec:
                    self.file_timepoints_override[p] = spec
                else:
                    self.file_timepoints_override.pop(p, None)
            if spec:
                self._log(f"Set timepoints '{spec}' for {len(ticked)} file(s).")
            else:
                self._log(f"Cleared the per-file timepoints override for {len(ticked)} file(s) "
                          f"(back to the shared default).")
            dlg.destroy()

        btn_row = ttk.Frame(dlg)
        btn_row.grid(row=3, column=0, columnspan=2, sticky='e', **pad)
        ttk.Button(btn_row, text="Apply", command=apply).pack(side='left', padx=4)
        ttk.Button(btn_row, text="Cancel", command=dlg.destroy).pack(side='left', padx=4)

    def _open_set_roi_dialog(self):
        """Per-file spatial crop (ROI), same pattern as the timepoints
        dialog: overrides the shared "Spatial ROI" on the Calibration & ROI
        tab for just the ticked file(s), so different files in one batch can
        each get their own crop. Coordinates are in each file's own source
        pixels/slices (before downsampling/isotropic resampling), end
        exclusive; an end beyond a file's size is trimmed to it."""
        ticked = self._ticked_inputs()
        if not ticked:
            self._log_popup("No files ticked", "Tick at least one file in the list first.", kind='error')
            return
        dlg = tk.Toplevel(self)
        dlg.title("Set crop (spatial ROI)")
        dlg.resizable(False, False)
        dlg.transient(self)
        pad = {'padx': 6, 'pady': 4}

        if len(ticked) == 1:
            ttk.Label(dlg, text=f"Applying to: {_decode_queue_entry(ticked[0]).name}").grid(
                row=0, column=0, columnspan=4, sticky='w', **pad)
        else:
            ttk.Label(dlg, text=f"Applying to {len(ticked)} ticked files.").grid(
                row=0, column=0, columnspan=4, sticky='w', **pad)
        ttk.Label(dlg, text="Leave an axis blank for its full range. This replaces the shared "
                             "Spatial ROI\n(Calibration & ROI tab) for these files.",
                  foreground="#555", justify='left').grid(row=1, column=0, columnspan=4,
                                                          sticky='w', **pad)

        cur = self.file_roi_override.get(ticked[0]) if len(ticked) == 1 else None
        units_frame = ttk.Frame(dlg)
        units_frame.grid(row=5, column=0, columnspan=4, sticky='w', **pad)
        bs_var = tk.BooleanVar(value=(cur.get("units", "pixels") == "bigstitcher") if cur
                                else True)
        ttk.Checkbutton(units_frame, text="Values are BigStitcher bounding-box coordinates",
                        variable=bs_var).pack(side='left')
        ttk.Label(units_frame, text="  dataset was downsampled:").pack(side='left')
        ds_var = tk.StringVar(value=f"{cur.get('bs_ds', 1.0):g}" if cur
                               else self.roi_bs_ds_var.get() or "1")
        ttk.Entry(units_frame, textvariable=ds_var, width=5).pack(side='left')
        ttk.Label(units_frame, text="x").pack(side='left')
        self._help_button(units_frame, BIGSTITCHER_ROI_HELP).pack(side='left', padx=(6, 0))
        vars_ = {}
        for i, ax in enumerate(('x', 'y', 'z')):
            sv, ev = tk.StringVar(), tk.StringVar()
            if cur and cur.get(ax):
                sv.set(f"{cur[ax][0]:g}")
                ev.set(f"{cur[ax][1]:g}")
            vars_[ax] = (sv, ev)
            ttk.Label(dlg, text=f"{ax.upper()} range:").grid(row=2 + i, column=0, sticky='e', **pad)
            ttk.Entry(dlg, textvariable=sv, width=10).grid(row=2 + i, column=1, **pad)
            ttk.Label(dlg, text="to").grid(row=2 + i, column=2)
            ttk.Entry(dlg, textvariable=ev, width=10).grid(row=2 + i, column=3, **pad)

        def apply():
            roi = {}
            try:
                for ax, (sv, ev) in vars_.items():
                    s_, e_ = sv.get().strip(), ev.get().strip()
                    if not s_ and not e_:
                        roi[ax] = None
                        continue
                    if not s_ or not e_:
                        raise ValueError(f"{ax.upper()} range: fill in both start and end, "
                                         f"or leave both blank")
                    s_i, e_i = _parse_coord(s_), _parse_coord(e_)
                    if not bs_var.get():
                        s_i, e_i = int(s_i), int(e_i)
                    if s_i < 0 or e_i <= s_i:
                        raise ValueError(f"{ax.upper()} range: need 0 <= min < max")
                    roi[ax] = (s_i, e_i)
                ds = _parse_coord(ds_var.get() or "1")
                if ds < 1:
                    raise ValueError("\"Dataset was downsampled\" must be 1 or more")
            except ValueError as exc:
                self._log_popup("Invalid crop", str(exc), kind='error')
                return
            has_crop = any(roi[ax] for ax in ('x', 'y', 'z'))
            roi["units"] = "bigstitcher" if bs_var.get() else "pixels"
            roi["bs_ds"] = ds
            for p in ticked:
                if has_crop:
                    self.file_roi_override[p] = dict(roi)
                else:
                    self.file_roi_override.pop(p, None)
                self._update_row_status(p)
            if has_crop:
                unit_note = (f" (BigStitcher coordinates, dataset downsampled {ds:g}x)"
                             if bs_var.get() else " (source pixels)")
                self._log(f"Set crop for {len(ticked)} file(s): "
                          + ", ".join(f"{ax.upper()} {roi[ax][0]:g}-{roi[ax][1]:g}"
                                      for ax in ('x', 'y', 'z') if roi[ax]) + unit_note)
            else:
                self._log(f"Cleared the per-file crop for {len(ticked)} file(s) "
                          f"(back to the shared Spatial ROI).")
            dlg.destroy()

        btn_row = ttk.Frame(dlg)
        btn_row.grid(row=6, column=0, columnspan=4, sticky='e', **pad)
        ttk.Button(btn_row, text="Apply", command=apply).pack(side='left', padx=4)
        ttk.Button(btn_row, text="Cancel", command=dlg.destroy).pack(side='left', padx=4)

    def _detect_luxendo_sessions_in(self, folder):
        """Returns a list of Luxendo session folder(s) found at or under
        `folder`: [folder] if it (or its 'raw' subfolder) directly is one, or
        every session found a few levels down (see core._find_luxendo_raw_dirs)
        if there's more than one nearby. Empty list if none found. Shared by
        _add_folder and by _add_files' handling of a selected .xml file that
        sits next to a Luxendo dataset instead of a .czi/.nd2/.tif/.tiff."""
        folder = Path(folder)
        if not folder.is_dir():
            return []
        if core._LUX_STACK_DIR_RE.match(folder.name):
            return [folder]
        for cand in (folder, folder / "raw"):
            if cand.is_dir() and any(core._LUX_STACK_DIR_RE.match(p.name)
                                      for p in cand.iterdir() if p.is_dir()):
                return [folder]
        found_raw_dirs = core._find_luxendo_raw_dirs(folder)
        if found_raw_dirs:
            return sorted({(p.parent if p.name.lower() == "raw" else p) for p in found_raw_dirs})
        return []

    def _add_files(self):
        """Add one or more .czi/.nd2/.tif/.tiff files at once -- the native
        file dialog supports the usual Ctrl/Shift multi-select. An .xml can
        also be picked (e.g. a BigStitcher/Luxendo bdv.xml living alongside
        the actual raw data) -- rather than adding the XML itself, this
        looks for a Luxendo dataset next to it (same check as 'Add
        Folder...') and queues that instead."""
        paths = filedialog.askopenfilenames(
            title="Select one or more .czi / .nd2 / .tif / .tiff files, or an .xml "
                  "next to a Luxendo dataset",
            filetypes=[("CZI / ND2 / TIFF / XML", "*.czi *.nd2 *.tif *.tiff *.xml"),
                       ("CZI / ND2 / TIFF", "*.czi *.nd2 *.tif *.tiff"),
                       ("BigStitcher / Luxendo XML", "*.xml"),
                       ("All files", "*.*")])
        if not paths:
            return
        direct, xml_paths = [], []
        for p in paths:
            (xml_paths if Path(p).suffix.lower() == ".xml" else direct).append(p)
        if direct:
            self._add_paths_to_queue(direct)
        for xp in xml_paths:
            sessions = self._detect_luxendo_sessions_in(Path(xp).parent)
            if sessions:
                self._add_paths_to_queue(sessions)
                if len(sessions) > 1:
                    self._log_popup("Multiple Luxendo sessions found", f"Found and added {len(sessions)} Luxendo session(s) near '{xp}'.", kind='info')
            else:
                self._log(f"Add Files: no Luxendo dataset found near '{Path(xp).name}'.")
                self._log_popup("No Luxendo dataset found", f"'{Path(xp).name}' doesn't look like it sits next to a Luxendo dataset "
                    f"(expected a 'raw' subfolder containing 'stack_..._channel_..._obj_...' "
                    f"subfolders nearby). Pick the actual .czi/.nd2/.tif/.tiff file, or the dataset "
                    f"folder itself via 'Add Folder...', instead.", kind='error')

    def _add_folder(self):
        """Add a folder: a Luxendo dataset (found directly, or a few levels
        down -- see core.find_luxendo_raw_dir) is added as one entry; if
        several separate Luxendo sessions are found a few levels down (e.g.
        pointing this at a folder that holds multiple sessions), every one
        of them is added as its own entry in one go. A numbered-ND2-series
        folder (files named Time#####_<series>[_Seq####].nd2, found either
        directly, one level down, or -- if "search ALL subfolders" is
        ticked -- at any depth) adds one entry per series found the same
        way. A plain folder holding .czi/.nd2/.tif/.tiff files has every
        one of them added at once. Tkinter can't multi-select folders in
        one dialog, so click this again to add sessions/folders that live
        in unrelated locations."""
        folder = filedialog.askdirectory(
            title="Select a folder: a Luxendo session/raw folder, an OME companion experiment "
                  "folder ('Position N...' subfolders), a folder of numbered-ND2-series files, "
                  "or a folder of .czi/.nd2/.tif/.tiff files")
        if not folder:
            return
        folder = Path(folder)

        sessions = self._detect_luxendo_sessions_in(folder)
        if sessions:
            self._add_paths_to_queue(sessions)
            if len(sessions) > 1:
                self._log_popup("Multiple Luxendo sessions found", f"Found and added {len(sessions)} Luxendo session(s) under '{folder}'.", kind='info')
            return

        # OME companion datasets: an experiment folder whose 'Position <N>...'
        # subfolders each hold a .ome companion file + per-timepoint TIFFs.
        # Added as ONE entry per experiment (positions are its tiles) -- and
        # checked before the plain-TIFF globbing below, which would otherwise
        # add every single t0001_561.tif as its own broken one-timepoint input.
        companion_datasets = core.find_ome_companion_datasets(
            folder, max_depth=8 if self.search_all_subfolders_var.get() else 3)
        if companion_datasets:
            self._add_paths_to_queue(companion_datasets)
            if len(companion_datasets) > 1:
                self._log_popup("Multiple OME companion datasets found",
                                f"Found and added {len(companion_datasets)} OME companion dataset(s) "
                                f"under '{folder}'.", kind='info')
            return

        nd2_series_entries = self._detect_nd2_series_in(folder, deep=self.search_all_subfolders_var.get())
        if nd2_series_entries:
            self._add_paths_to_queue(nd2_series_entries)
            if len(nd2_series_entries) > 1:
                self._log_popup("Multiple ND2 series found", f"Found and added {len(nd2_series_entries)} numbered-ND2 series under "
                    f"'{folder}'.", kind='info')
            return

        candidates = sorted(p for pat in INPUT_GLOB_PATTERNS for p in folder.glob(pat))
        if candidates:
            self._add_paths_to_queue(candidates)
            return

        self._log(f"Add Folder: no files found directly in '{folder}'.")
        look_deeper = messagebox.askyesno(
            "No files found",
            "No files found within this folder.\n\nWould you like to look into the subfolders?")
        if not look_deeper:
            return

        if self.search_all_subfolders_var.get():
            # Advanced setting is on: skip straight to a full, unlimited-depth search.
            self._log(f"Add Folder: searching all subfolders of '{folder}' ...")
            deep_entries = self._detect_nd2_series_in(folder, deep=True)
            deep_entries += self._all_subfolder_candidates(folder)
            if deep_entries:
                self._add_paths_to_queue(deep_entries)
            else:
                self._log(f"Add Folder: no files found in '{folder}' or any of its subfolders.")
                self._log_popup("No files found", "No .czi/.nd2/.tif/.tiff files found in this folder or any of its subfolders.", kind='info')
            return

        # Default: only one level down -- files directly inside each immediate
        # subfolder, but not inside *their* subfolders.
        self._log(f"Add Folder: searching one level down in '{folder}' ...")
        one_level_candidates = self._one_level_subfolder_candidates(folder)
        if one_level_candidates:
            self._add_paths_to_queue(one_level_candidates)
            return

        self._log(f"Add Folder: no files found one level down in '{folder}'.")
        go_deeper = messagebox.askyesno(
            "Still no files found",
            "No files found in the immediate subfolders either.\n\nWould you like to search "
            "ALL subfolders, including nested ones?")
        if not go_deeper:
            return
        self._log(f"Add Folder: searching all subfolders of '{folder}' ...")
        deep_entries = self._detect_nd2_series_in(folder, deep=True)
        deep_entries += self._all_subfolder_candidates(folder)
        if deep_entries:
            self._add_paths_to_queue(deep_entries)
        else:
            self._log(f"Add Folder: no files found in '{folder}' or any of its subfolders.")
            self._log_popup("No files found", "No .czi/.nd2/.tif/.tiff files found in this folder or any of its subfolders.", kind='info')

    @staticmethod
    def _detect_nd2_series_in(folder, deep=False):
        """Like _detect_luxendo_sessions_in, but for numbered-ND2-series
        folders (see core.find_numbered_nd2_series) -- checks the folder
        itself, then (if nothing there) either one level down (deep=False,
        the default) or every subfolder at any depth (deep=True, when
        "search ALL subfolders" is ticked) in its subfolders. Returns
        encoded queue-entry strings (see _encode_nd2_series_queue_entry),
        one per series found."""
        entries = [_encode_nd2_series_queue_entry(folder, s)
                   for s in core.find_numbered_nd2_series(folder)]
        if entries:
            return entries
        subfolders = ((p for p in folder.rglob('*') if p.is_dir()) if deep
                      else (p for p in folder.iterdir() if p.is_dir()))
        for sub in sorted(subfolders):
            entries += [_encode_nd2_series_queue_entry(sub, s)
                        for s in core.find_numbered_nd2_series(sub)]
        return entries

    @staticmethod
    def _one_level_subfolder_candidates(folder):
        """Files directly inside each immediate subfolder of `folder` -- not
        recursing into those subfolders' own subfolders."""
        found = []
        for sub in sorted(p for p in folder.iterdir() if p.is_dir()):
            for pat in INPUT_GLOB_PATTERNS:
                found += list(sub.glob(pat))
        return sorted(p for p in set(found) if not _is_companion_member_file(p))

    @staticmethod
    def _all_subfolder_candidates(folder):
        """Files anywhere under `folder`, at any depth."""
        found = []
        for pat in INPUT_GLOB_PATTERNS:
            found += list(folder.rglob(pat))
        return sorted(p for p in set(found) if not _is_companion_member_file(p))

    def _remove_selected_inputs(self):
        """Removes every ticked file/folder from the queue (renamed from
        'Remove Selected' -- selection is now the tick, not a listbox
        highlight)."""
        ticked = set(self._ticked_inputs())
        if not ticked:
            self._log_popup("Nothing ticked", "Tick the file(s) you want to remove first.", kind='info')
            return
        self.input_queue = [p for p in self.input_queue if p not in ticked]
        for p in ticked:
            self._input_queue_keys.discard(self._dedupe_key(p))
            self.file_check_vars.pop(p, None)
            self.file_calibration.pop(p, None)
            self.file_pixel_override.pop(p, None)
            self.file_timepoints_override.pop(p, None)
            self.file_roi_override.pop(p, None)
            self.file_status_widgets.pop(p, None)
            self.file_size.pop(p, None)
            self.file_size_widgets.pop(p, None)
            self.file_finished.discard(p)
            self.file_del_widgets.pop(p, None)
        self._refresh_input_listbox()
        self._log(f"Removed {len(ticked)} ticked file(s) from the queue.")

    def _clear_input_queue(self):
        n = len(self.input_queue)
        self.input_queue = []
        self._input_queue_keys.clear()
        self.file_check_vars.clear()
        self.file_calibration.clear()
        self.file_pixel_override.clear()
        self.file_timepoints_override.clear()
        self.file_roi_override.clear()
        self.file_status_widgets.clear()
        self.file_size.clear()
        self.file_size_widgets.clear()
        self.file_finished.clear()
        self.file_del_widgets.clear()
        self._refresh_input_listbox()
        self._log(f"Cleared the queue ({n} file(s) removed).")



    def _build_calib_tab(self, tab, pad):
        tab = self._make_scrollable_tab(tab)
        select_frame = ttk.Frame(tab)
        select_frame.grid(row=0, column=0, columnspan=6, sticky='w', **pad)
        ttk.Label(select_frame, text="File:").pack(side='left')
        self.calib_file_var = tk.StringVar()
        self.calib_file_combo = ttk.Combobox(select_frame, textvariable=self.calib_file_var,
                                              values=[], state="readonly", width=50)
        self.calib_file_combo.pack(side='left', padx=(4, 0))
        self.read_metadata_btn2 = ttk.Button(select_frame, text="Detect metadata",
                                              command=self._detect_calibration_from_dropdown)
        self.read_metadata_btn2.pack(side='left', padx=(8, 0))
        self._help_button(select_frame,
                          "Everything on this tab (pixel size, spatial ROI) applies to every "
                          "file converted, not just the one picked here -- this dropdown (kept "
                          "in sync with the Input/Output queue) is only for picking which file "
                          "\"Detect metadata\" inspects, to help you fill in the fields below. "
                          "For settings that genuinely differ per file, use \"Set Pixel Size for "
                          "Ticked File(s)...\" or \"Set Timepoints for Ticked File(s)...\" on the "
                          "Input/Output tab instead.").pack(side='left', padx=(6, 0))

        ttk.Label(tab, text="Pixel size, in micrometers -- leave all three blank to "
                             "auto-detect from each file's own metadata:").grid(
            row=1, column=0, columnspan=6, sticky='w', **pad)
        ttk.Label(tab, text="X:").grid(row=2, column=0, sticky='e', **pad)
        self.px_x_var = tk.StringVar()
        ttk.Entry(tab, textvariable=self.px_x_var, width=10).grid(row=2, column=1, sticky='w', **pad)
        ttk.Label(tab, text="Y:").grid(row=2, column=2, sticky='e', **pad)
        self.px_y_var = tk.StringVar()
        ttk.Entry(tab, textvariable=self.px_y_var, width=10).grid(row=2, column=3, sticky='w', **pad)
        ttk.Label(tab, text="Z:").grid(row=2, column=4, sticky='e', **pad)
        self.px_z_var = tk.StringVar()
        ttk.Entry(tab, textvariable=self.px_z_var, width=10).grid(row=2, column=5, sticky='w', **pad)

        ttk.Separator(tab, orient='horizontal').grid(row=3, column=0, columnspan=6, sticky='ew', pady=10)
        tiff_override_header = ttk.Frame(tab)
        tiff_override_header.grid(row=4, column=0, columnspan=6, sticky='w', **pad)
        ttk.Label(tiff_override_header, text="TIFF-only overrides (only needed if a TIFF has no "
                                              "usable axis metadata):").pack(side='left')
        self._help_button(tiff_override_header,
                          "Only read for a .tif/.tiff input -- ignored for every other format "
                          "(.czi, .nd2, .h5, Luxendo), which already carry this information in "
                          "their own metadata. A plain TIFF often doesn't declare which axis is "
                          "which, so leave these blank first and only fill them in if the "
                          "detected dataset (see the summary below, or a wrong-looking result) "
                          "shows the axes were guessed incorrectly.\n\n"
                          "\"Axis order\" is the order the TIFF's dimensions are actually stored "
                          "in, using T (time), Z, C (channel), Y, X -- e.g. \"TZCYX\" for a "
                          "file where time varies slowest and X fastest. \"Channels\"/\"Z "
                          "slices\"/\"Timepoints\" are the counts along those axes, only needed "
                          "if the TIFF's own page count can't be split unambiguously into them "
                          "on its own (e.g. a single-page-per-timepoint stack where the number "
                          "of channels can't otherwise be inferred).").pack(side='left', padx=(6, 0))

        ttk.Label(tab, text="Axis order, e.g. TZCYX:").grid(row=5, column=0, sticky='e', **pad)
        self.order_var = tk.StringVar()
        ttk.Entry(tab, textvariable=self.order_var, width=10).grid(row=5, column=1, sticky='w', **pad)

        ttk.Label(tab, text="Channels:").grid(row=6, column=0, sticky='e', **pad)
        self.tiff_channels_var = tk.StringVar()
        ttk.Entry(tab, textvariable=self.tiff_channels_var, width=6).grid(row=6, column=1, sticky='w', **pad)

        ttk.Label(tab, text="Z slices:").grid(row=7, column=0, sticky='e', **pad)
        self.tiff_slices_var = tk.StringVar()
        ttk.Entry(tab, textvariable=self.tiff_slices_var, width=6).grid(row=7, column=1, sticky='w', **pad)

        ttk.Label(tab, text="Timepoints (frames):").grid(row=8, column=0, sticky='e', **pad)
        self.tiff_frames_var = tk.StringVar()
        ttk.Entry(tab, textvariable=self.tiff_frames_var, width=6).grid(row=8, column=1, sticky='w', **pad)

        ttk.Separator(tab, orient='horizontal').grid(row=9, column=0, columnspan=6, sticky='ew', pady=10)

        self.dataset_summary_var = tk.StringVar(value="(no file inspected yet)")
        ttk.Label(tab, textvariable=self.dataset_summary_var, foreground="#555",
                  wraplength=680, justify='left').grid(row=10, column=0, columnspan=6, sticky='w', **pad)

        ttk.Separator(tab, orient='horizontal').grid(row=11, column=0, columnspan=6, sticky='ew', pady=10)

        ttk.Label(tab, text="Timepoints to resave (blank = all; overridable per file from the "
                             "Input/Output tab). Examples: '0-9'  '20-40:2'  '0-4,10,20-24'").grid(
            row=12, column=0, columnspan=6, sticky='w', **pad)
        self.timepoints_var = tk.StringVar()
        ttk.Entry(tab, textvariable=self.timepoints_var, width=34).grid(
            row=13, column=0, columnspan=3, sticky='w', **pad)
        self.timepoint_count_var = tk.StringVar(value="")
        ttk.Label(tab, textvariable=self.timepoint_count_var, foreground="#555").grid(
            row=13, column=3, columnspan=3, sticky='w', **pad)

        self.channel_names_var = tk.StringVar(value="(read metadata to see channel names/ids)")
        ttk.Label(tab, textvariable=self.channel_names_var, foreground="#555",
                  wraplength=680, justify='left').grid(row=14, column=0, columnspan=6, sticky='w', **pad)

        ttk.Separator(tab, orient='horizontal').grid(row=15, column=0, columnspan=6, sticky='ew', pady=10)
        ttk.Label(tab, text="Flip tiles or channels in an existing XML:", wraplength=680,
                  justify='left').grid(row=16, column=0, columnspan=6, sticky='w', **pad)
        ttk.Button(tab, text="Modify existing XML...",
                   command=self._open_modify_xml_dialog).grid(row=17, column=0, sticky='w', **pad)

        ttk.Separator(tab, orient='horizontal').grid(row=18, column=0, columnspan=6, sticky='ew', pady=10)
        ttk.Label(tab, text="Spatial ROI -- crop the dataset before resaving. Leave both "
                             "start/end blank for the full range.").grid(
            row=19, column=0, columnspan=6, sticky='w', **pad)

        self.x_start_var, self.x_end_var = tk.StringVar(), tk.StringVar()
        self.y_start_var, self.y_end_var = tk.StringVar(), tk.StringVar()
        self.z_start_var, self.z_end_var = tk.StringVar(), tk.StringVar()

        def roi_row(label, row, sv, ev):
            ttk.Label(tab, text=label).grid(row=row, column=0, sticky='e', **pad)
            ttk.Entry(tab, textvariable=sv, width=10).grid(row=row, column=1, **pad)
            ttk.Label(tab, text="to").grid(row=row, column=2)
            ttk.Entry(tab, textvariable=ev, width=10).grid(row=row, column=3, **pad)

        roi_row("X range:", 20, self.x_start_var, self.x_end_var)
        roi_row("Y range:", 21, self.y_start_var, self.y_end_var)
        roi_row("Z range:", 22, self.z_start_var, self.z_end_var)

        _saved_roi_units = self._app_settings.get("roi_units", {})
        roi_units_frame = ttk.Frame(tab)
        roi_units_frame.grid(row=23, column=0, columnspan=6, sticky='w', **pad)
        self.roi_bigstitcher_var = tk.BooleanVar(value=_saved_roi_units.get("bigstitcher", True))
        ttk.Checkbutton(roi_units_frame, text="Values are BigStitcher bounding-box coordinates",
                        variable=self.roi_bigstitcher_var).pack(side='left')
        ttk.Label(roi_units_frame, text="  dataset was downsampled:").pack(side='left')
        self.roi_bs_ds_var = tk.StringVar(value=_saved_roi_units.get("downsample", "1"))
        ttk.Entry(roi_units_frame, textvariable=self.roi_bs_ds_var, width=5).pack(side='left')
        ttk.Label(roi_units_frame, text="x").pack(side='left')
        self._help_button(roi_units_frame, BIGSTITCHER_ROI_HELP).pack(side='left', padx=(6, 0))
        for _v in (self.roi_bigstitcher_var, self.roi_bs_ds_var):
            _v.trace_add("write", self._save_roi_units_setting)

    def _save_roi_units_setting(self, *_args):
        self._app_settings["roi_units"] = {"bigstitcher": self.roi_bigstitcher_var.get(),
                                            "downsample": self.roi_bs_ds_var.get()}
        _save_app_settings(self._app_settings)

    def _shared_roi_downsample(self):
        try:
            f = _parse_coord(self.roi_bs_ds_var.get() or "1")
            return f if f >= 1 else 1.0
        except ValueError:
            return 1.0

    def _build_advanced_tab(self, tab, pad):
        _saved_advanced = self._app_settings.get("advanced_settings", {})
        advanced_remember_frame = ttk.Frame(tab)
        advanced_remember_frame.grid(row=0, column=0, columnspan=3, sticky='w', **pad)
        self.advanced_settings_remember_var = tk.BooleanVar(value=bool(_saved_advanced))
        ttk.Checkbutton(advanced_remember_frame, text="Remember these advanced settings",
                        variable=self.advanced_settings_remember_var,
                        command=self._save_advanced_settings).pack(side='left')
        self._help_button(advanced_remember_frame,
                          "Covers Pyramid levels, Z chunk size, Compressor, Compression level, "
                          "\"Add Folder...\" subfolder search depth, and \"Show full console "
                          "output\". Does NOT cover \"XML only\" -- that one's left un-remembered "
                          "on purpose, so it can never silently persist as a surprising default "
                          "that skips writing actual data next time you open this app expecting "
                          "a normal conversion.").pack(side='left', padx=(6, 0))

        ttk.Label(tab, text="Pyramid levels (1 disables the pyramid):").grid(row=1, column=0, sticky='e', **pad)
        self.pyramid_var = tk.StringVar(value=_saved_advanced.get("pyramid", "3"))
        ttk.Spinbox(tab, from_=1, to=8, textvariable=self.pyramid_var, width=6).grid(row=1, column=1, sticky='w', **pad)

        ttk.Label(tab, text="Z chunk size:").grid(row=2, column=0, sticky='e', **pad)
        self.chunkz_var = tk.StringVar(value=_saved_advanced.get("chunkz", "8"))
        ttk.Spinbox(tab, from_=1, to=256, textvariable=self.chunkz_var, width=6).grid(row=2, column=1, sticky='w', **pad)

        ttk.Label(tab, text="Compressor:").grid(row=3, column=0, sticky='e', **pad)
        self.compressor_var = tk.StringVar(value=_saved_advanced.get("compressor", "zstd"))
        ttk.Combobox(tab, textvariable=self.compressor_var, values=["zstd", "lz4", "blosclz", "zlib"],
                     width=8, state="readonly").grid(row=3, column=1, sticky='w', **pad)

        ttk.Label(tab, text="Compression level (0-9):").grid(row=4, column=0, sticky='e', **pad)
        self.complevel_var = tk.StringVar(value=_saved_advanced.get("complevel", "3"))
        ttk.Spinbox(tab, from_=0, to=9, textvariable=self.complevel_var, width=6).grid(row=4, column=1, sticky='w', **pad)

        adv_checks_frame = ttk.Frame(tab)
        adv_checks_frame.grid(row=5, column=1, columnspan=2, sticky='w', **pad)
        self.xml_only_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(adv_checks_frame, text="XML only -- don't read/write any data, just "
                                                "rebuild the .xml from whatever's already in "
                                                "the .ome.zarr",
                        variable=self.xml_only_var).pack(anchor='w')

        self.search_all_subfolders_var = tk.BooleanVar(
            value=_saved_advanced.get("search_all_subfolders", False))
        search_all_frame = ttk.Frame(tab)
        search_all_frame.grid(row=6, column=1, columnspan=2, sticky='w', **pad)
        ttk.Checkbutton(search_all_frame, text="\"Add Folder...\": search ALL subfolders, not "
                                                "just one level down",
                        variable=self.search_all_subfolders_var).pack(side='left')
        self._help_button(search_all_frame,
                          "Controls how deep Add Folder looks: off (the default) checks the "
                          "folder itself and one level down; on, it searches every subfolder at "
                          "any depth. Applies both to numbered-ND2-series detection (grouped "
                          "correctly regardless of depth) and, if nothing was found that way, to "
                          "plain .czi/.nd2/.tif/.tiff files.").pack(side='left', padx=(6, 0))

        self.verbose_console_var = tk.BooleanVar(value=_saved_advanced.get("verbose_console", False))
        verbose_frame = ttk.Frame(tab)
        verbose_frame.grid(row=7, column=1, columnspan=2, sticky='w', **pad)
        ttk.Checkbutton(verbose_frame, text="Show full console output (raw Fiji / BigStitcher / "
                                             "Mastodon internals)",
                        variable=self.verbose_console_var).pack(side='left')
        self._help_button(verbose_frame,
                          "Off (the default): the log below only shows the important stuff -- "
                          "files detected, conversions/tracking started and finished, warnings, "
                          "errors, and watchdog kills. On: also shows the raw per-timepoint/"
                          "per-view chatter (ND2 metadata reads, SLF4J and launcher boilerplate, "
                          "individual detection/linking steps, [xml] updates, ...) -- useful for "
                          "diagnosing something that looks wrong, but a lot to read through "
                          "during normal operation. This only changes what's echoed here -- the "
                          "per-file *_tracking.log (Mastodon tab, if \"Write log\" is on) always "
                          "gets the full detail either way.").pack(side='left', padx=(6, 0))

        for _v in (self.pyramid_var, self.chunkz_var, self.compressor_var, self.complevel_var,
                   self.search_all_subfolders_var, self.verbose_console_var):
            _v.trace_add("write", self._save_advanced_settings)

    def _save_advanced_settings(self, *_args):
        if self.advanced_settings_remember_var.get():
            self._app_settings["advanced_settings"] = {
                "pyramid": self.pyramid_var.get(),
                "chunkz": self.chunkz_var.get(),
                "compressor": self.compressor_var.get(),
                "complevel": self.complevel_var.get(),
                "search_all_subfolders": self.search_all_subfolders_var.get(),
                "verbose_console": self.verbose_console_var.get(),
            }
        else:
            self._app_settings.pop("advanced_settings", None)
        _save_app_settings(self._app_settings)

    def _get_downsample_xy_factor(self):
        """Returns (factor, error) -- factor is a float >= 1, error is a
        message string if the custom field is invalid."""
        preset = self.downsample_preset_var.get()
        if preset == "1x (none)":
            return 1.0, None
        if preset != "Custom...":
            return float(preset.rstrip("x")), None
        raw = self.downsample_custom_var.get().strip()
        if not raw:
            return None, "Downsampling: \"Custom...\" is selected but no factor was entered."
        try:
            factor = float(raw)
        except ValueError:
            return None, "Downsampling: custom factor must be a number."
        if factor < 1:
            return None, "Downsampling: custom factor must be 1 or greater."
        return factor, None

    def _make_scrollable_tab(self, tab):
        """Wraps a notebook page in a vertically-scrollable canvas and
        returns the inner frame to actually build content into -- for tabs
        (like Mastodon Tracking) that can end up taller than the notebook's
        fixed pane height. Everything downstream just grids onto the
        returned frame exactly as it would onto a plain tab."""
        canvas = tk.Canvas(tab, highlightthickness=0)
        vscroll = ttk.Scrollbar(tab, orient='vertical', command=canvas.yview)
        canvas.configure(yscrollcommand=vscroll.set)
        canvas.pack(side='left', fill='both', expand=True)
        vscroll.pack(side='right', fill='y')

        inner = ttk.Frame(canvas)
        window_id = canvas.create_window((0, 0), window=inner, anchor='nw')

        def _on_inner_configure(_event):
            canvas.configure(scrollregion=canvas.bbox('all'))
        inner.bind('<Configure>', _on_inner_configure)

        def _on_canvas_configure(event):
            canvas.itemconfigure(window_id, width=event.width)
        canvas.bind('<Configure>', _on_canvas_configure)

        # Mouse wheel only scrolls this canvas while the pointer is actually
        # over it -- bound/unbound on hover so it doesn't hijack scrolling
        # anywhere else in the app.
        def _on_mousewheel(event):
            canvas.yview_scroll(int(-1 * (event.delta / 120)), "units")
        def _on_mousewheel_linux_up(_event):
            canvas.yview_scroll(-1, "units")
        def _on_mousewheel_linux_down(_event):
            canvas.yview_scroll(1, "units")
        def _bind_mousewheel(_event):
            canvas.bind_all("<MouseWheel>", _on_mousewheel)
            canvas.bind_all("<Button-4>", _on_mousewheel_linux_up)
            canvas.bind_all("<Button-5>", _on_mousewheel_linux_down)
        def _unbind_mousewheel(_event):
            canvas.unbind_all("<MouseWheel>")
            canvas.unbind_all("<Button-4>")
            canvas.unbind_all("<Button-5>")
        canvas.bind('<Enter>', _bind_mousewheel)
        canvas.bind('<Leave>', _unbind_mousewheel)

        return inner

    def _build_mastodon_tab(self, tab, pad):
        """Optional Mastodon (Fiji) tracking, run automatically after each
        successful conversion pass -- for a live-append Luxendo dataset this
        means one incremental catch-up pass (new timepoints only, linked to
        the previously-tracked ones) after every watch-folder scan that
        wrote something new; for a one-shot file/folder conversion it just
        means "track everything once it's done". Either way, this tab only
        configures the settings -- there's no separate check-interval here,
        it simply piggybacks on however often the Watch Folder tab already
        checks for new/changed data."""
        tab = self._make_scrollable_tab(tab)
        tab.columnconfigure(1, weight=1)

        # Covers everything from the enable checkbox down through "Stop
        # tracking after", including the Fiji executable path -- one shared
        # "Remember" checkbox for the whole section (see
        # _save_mastodon_general_setting). NOT the hide-window row, which
        # is currently disabled and saves unconditionally on its own when
        # it isn't, or "Re-track timepoints already done", which is
        # deliberately never persisted at all.
        _saved_general = self._app_settings.get("mastodon_general", {})

        enable_frame = ttk.Frame(tab)
        enable_frame.grid(row=0, column=0, columnspan=3, sticky='w', **pad)
        self.mastodon_enabled_var = tk.BooleanVar(value=_saved_general.get("enabled", False))
        _mastodon_style = ttk.Style()
        _mastodon_style.configure("MastodonGreen.TCheckbutton",
                                   foreground="#4C8C2B", font=("TkDefaultFont", 9, "bold"))
        ttk.Checkbutton(enable_frame, text="Track new timepoints with Mastodon (Fiji)",
                        variable=self.mastodon_enabled_var,
                        style="MastodonGreen.TCheckbutton").pack(side='left')
        self._help_button(enable_frame,
                          "Runs Mastodon's Advanced DoG detector + LAP Linker on whatever "
                          "timepoints just finished converting, incrementally -- it never "
                          "re-tracks timepoints already done. Produces a <name>.mastodon "
                          "project and a <name>_tracked.csv next to the .xml.\n\n"
                          "There's no separate check-interval here -- a tracking pass runs "
                          "right after each conversion, so for a watched/live-append folder "
                          "it follows the \"Check for new files every ...\" interval on the "
                          "\"2. Watch Folder\" tab. For a manual \"Convert file(s)\" run, "
                          "tracking just runs once, right after.").pack(side='left', padx=(6, 0))

        self.mastodon_general_remember_var = tk.BooleanVar(value=bool(_saved_general))
        ttk.Checkbutton(enable_frame, text="Remember",
                        variable=self.mastodon_general_remember_var,
                        command=self._save_mastodon_general_setting).pack(side='left', padx=(10, 0))

        fiji_row_frame = ttk.Frame(tab)
        fiji_row_frame.grid(row=1, column=0, columnspan=3, sticky='ew', **pad)
        ttk.Label(fiji_row_frame, text="Fiji executable:").pack(side='left')
        # Falls back to the old top-level "fiji_executable" key if this hasn't
        # been saved under the merged mastodon_general bundle yet -- so a path
        # remembered before the two "Remember" checkboxes were merged into one
        # doesn't just vanish the first time this loads afterward.
        self.fiji_exe_var = tk.StringVar(
            value=_saved_general.get("fiji_executable", self._app_settings.get("fiji_executable", "")))
        ttk.Entry(fiji_row_frame, textvariable=self.fiji_exe_var).pack(
            side='left', fill='x', expand=True, padx=(6, 0))
        ttk.Button(fiji_row_frame, text="Browse...", command=self._browse_fiji_exe).pack(
            side='left', padx=(4, 0))
        self._help_button(fiji_row_frame,
                          "The Fiji/ImageJ executable to run, e.g. ImageJ-win64.exe, "
                          "ImageJ-linux64, or Contents/MacOS/ImageJ-macosx inside Fiji.app. "
                          "Must have the Mastodon (and BigStitcher, for reading the "
                          ".ome.zarr) update sites enabled. Covered by the single \"Remember\" "
                          "checkbox above, along with everything else in this section.").pack(
            side='left', padx=(6, 0))
        # Saving this is handled by the "Remember" checkbox up by "Track new
        # timepoints..." (mastodon_general_remember_var) -- one shared
        # checkbox for the whole section, rather than a second, separate one
        # just for this field. Still needs its own trace so typing/browsing
        # a new path gets picked up immediately, not only when some OTHER
        # field in the section happens to change.
        self.fiji_exe_var.trace_add("write", self._save_mastodon_general_setting)

        hide_frame = ttk.Frame(tab)
        hide_frame.grid(row=2, column=0, columnspan=3, sticky='w', **pad)
        self.fiji_hide_window_var = tk.BooleanVar(value=_saved_general.get("batch_mode", False))
        ttk.Checkbutton(hide_frame, text="Run Fiji in the background (hide its window while tracking)",
                        variable=self.fiji_hide_window_var).pack(side='left')
        self._help_button(hide_frame,
                          "Ticks ImageJ's own \"batch mode\" flag (Prefs.setBatchMode) for the "
                          "tracking pass, which plenty of ImageJ/plugin code checks before "
                          "creating or showing a window in the first place -- rather than the "
                          "old approach (running Fiji on a separate, never-displayed Windows "
                          "desktop), which turned out unreliable: a lingering Fiji process could "
                          "end up holding a lock on the dataset's .settings.xml, and in some "
                          "environments Fiji failed to start at all under it. Fiji's own "
                          "--headless flag still isn't an option either way -- Mastodon's own "
                          "project-opening code needs a real (if unused) display and throws "
                          "under it. Whether this also suppresses Mastodon's own tracking-view "
                          "window specifically (as opposed to ImageJ's core windows, which "
                          "batch mode reliably covers) depends on whether Mastodon's own code "
                          "checks this same flag internally -- worth confirming visually the "
                          "first time this is turned on.").pack(side='left', padx=(6, 0))

        output_frame = ttk.Frame(tab)
        output_frame.grid(row=3, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(output_frame, text="Also write:").pack(side='left')
        self.mastodon_write_csv_var = tk.BooleanVar(value=_saved_general.get("write_csv", False))
        self.mastodon_write_csv_checkbox = ttk.Checkbutton(
            output_frame, text="CSV export", variable=self.mastodon_write_csv_var)
        self.mastodon_write_csv_checkbox.pack(side='left', padx=(8, 0))
        self.mastodon_write_log_var = tk.BooleanVar(value=_saved_general.get("write_log", False))
        ttk.Checkbutton(output_frame, text="Log file", variable=self.mastodon_write_log_var).pack(
            side='left', padx=(8, 0))
        self.mastodon_keep_params_json_var = tk.BooleanVar(
            value=_saved_general.get("keep_params_json", False))
        ttk.Checkbutton(output_frame, text="Keep the params JSON",
                        variable=self.mastodon_keep_params_json_var).pack(side='left', padx=(8, 0))
        self._help_button(output_frame,
                          "Only the <name>.mastodon project is kept by default. Tick any of "
                          "these to also get: a <name>_tracked.csv spot export; a "
                          "<name>_tracking.log with what each pass did (also the main way to "
                          "tell what happened if a pass times out or fails); or to keep the "
                          "small <name>_tracking_params.json handoff file instead of it being "
                          "deleted right after each run.").pack(side='left', padx=(6, 0))

        retrack_frame = ttk.Frame(tab)
        retrack_frame.grid(row=4, column=0, columnspan=3, sticky='w', padx=(24, 4), pady=(0, 4))
        self.mastodon_force_retrack_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(retrack_frame, text="Re-track timepoints already done",
                        variable=self.mastodon_force_retrack_var,
                        command=self._on_force_retrack_toggled).pack(side='left')
        self._help_button(retrack_frame,
                          "Off by default. When ticked, the NEXT tracking pass for a dataset "
                          "discards its existing .mastodon project (and exported CSV) entirely "
                          "and redoes detection+linking from scratch over every currently-"
                          "complete timepoint, exactly as if nothing had ever been tracked for "
                          "it before -- rather than only picking up new timepoints, which is "
                          "the normal, default behavior.\n\n"
                          "This is destructive: any manual correction made directly in "
                          "Mastodon's own GUI is discarded along with everything else -- "
                          "there's no attempt to tell a manual fix apart from an automated "
                          "detection, so nothing is spared. Useful after changing detector/"
                          "linker settings and wanting a genuinely clean redo, not for picking "
                          "up a manual correction (which the CSV already does on its own now -- "
                          "just re-run tracking on the file normally, with this left "
                          "unticked).\n\n"
                          "Untick it again after the redo -- it isn't a one-shot switch, it "
                          "stays on and keeps discarding-and-redoing every pass for as long as "
                          "it's ticked.").pack(side='left', padx=(6, 0))

        interp_frame = ttk.Frame(tab)
        interp_frame.grid(row=5, column=0, columnspan=3, sticky='w', padx=(24, 4), pady=(0, 4))
        self.mastodon_interpolate_gaps_var = tk.BooleanVar(
            value=_saved_general.get("interpolate_gaps", False))
        ttk.Checkbutton(interp_frame, text="Interpolate missing spots (fill gap-closing gaps) "
                                            "into the CSV",
                        variable=self.mastodon_interpolate_gaps_var).pack(side='left')
        self._help_button(interp_frame,
                          "Fiji's own \"Plugins > Spots management > Transform spots > "
                          "Interpolate missing spots\" command does this in the project itself "
                          "(see "
                          "https://mastodon.readthedocs.io/en/latest/docs/partC/tomancak/"
                          "spotsmanagement.html): when \"Allow gap closing\" above bridges a "
                          "track across timepoints with no detected spot, that gap has no "
                          "coordinates at all in between -- just the two real spots on either "
                          "side of it. This does the same thing (straight-line position "
                          "interpolation between the two spots the gap-closing link connects) "
                          "but only into the exported CSV -- it never adds a spot to the actual "
                          ".mastodon project, and (unlike the real command) doesn't interpolate "
                          "ellipsoid/radius, only X/Y/Z, since that's all the longest-track crop "
                          "above -- the main reason to want coordinates for every timepoint -- "
                          "actually uses. Interpolated rows are marked with an \"Interpolated\" "
                          "column in the CSV so they're easy to tell apart from real detections. "
                          "Needs \"CSV export\" above turned on -- there's nothing for this to "
                          "write into otherwise.").pack(side='left', padx=(6, 0))

        compute_features_frame = ttk.Frame(tab)
        compute_features_frame.grid(row=6, column=0, columnspan=3, sticky='w', padx=(24, 4), pady=(0, 4))
        self.mastodon_compute_features_var = tk.BooleanVar(
            value=_saved_general.get("compute_features", True))
        ttk.Checkbutton(compute_features_frame, text="Compute features after tracking",
                        variable=self.mastodon_compute_features_var).pack(side='left')
        self._help_button(compute_features_frame,
                          "Runs Mastodon's spot feature computation (intensity, ellipsoid shape, "
                          "track length, etc.) right after each tracking pass -- ON by default, "
                          "matching earlier behavior. This is a hard on/off switch: unticking it "
                          "always skips feature computation, even with \"CSV export\" above "
                          "ticked -- CSV export doesn't actually need it (TrackID/X/Y/Z, and "
                          "everything the longest-track crop and \"Interpolate missing spots\" "
                          "use, come straight from the tracked spot positions either way), it "
                          "just means the CSV's extra feature columns (intensity, ellipsoid, "
                          "etc.) are left blank instead of filled in. Untick this to speed up a "
                          "pass when you don't need those extra columns or need features saved "
                          "into the .mastodon project either. Also controls what \"Regenerate "
                          "CSV\" does below, near \"Run Mastodon Now\".").pack(side='left', padx=(6, 0))

        # "Channel to track" (setupId) -- lives up here, prominent and above
        # "Stop tracking after", since which channel gets tracked matters
        # well beyond just the "Longest-track crop" section further down
        # (where this used to live). Still saved as part of "mastodon_detector"
        # (see _save_mastodon_detector_setting) -- that "Remember" checkbox
        # is down by "Advanced DoG detector:" below.
        channel_frame = ttk.Frame(tab)
        channel_frame.grid(row=7, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(channel_frame, text="Channel to track:").pack(side='left')
        self.mastodon_channel_var = tk.StringVar(
            value=self._app_settings.get("mastodon_detector", {}).get("setupId", "0"))
        ttk.Spinbox(channel_frame, from_=0, to=63, textvariable=self.mastodon_channel_var,
                    width=5).pack(side='left', padx=(4, 0))
        self._help_button(channel_frame,
                          "Which channel (BDV/BigStitcher \"setup\", 0-indexed) the detector "
                          "reads for spot detection, if the dataset being tracked has more than "
                          "one. 0 is the first/only channel -- leave this at 0 for a "
                          "single-channel dataset (e.g. one already split out per channel, like "
                          "these numbered-ND2-series conversions usually are).").pack(
            side='left', padx=(6, 0))
        self.mastodon_channel_var.trace_add("write", self._save_mastodon_detector_setting)

        limit_frame = ttk.Frame(tab)
        limit_frame.grid(row=8, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(limit_frame, text="Stop tracking after:").pack(side='left')
        self.mastodon_max_timepoints_var = tk.StringVar(value=_saved_general.get("max_timepoints", ""))
        ttk.Entry(limit_frame, textvariable=self.mastodon_max_timepoints_var, width=6).pack(
            side='left', padx=(4, 0))
        ttk.Label(limit_frame, text="timepoints").pack(side='left', padx=(4, 0))
        self._help_button(limit_frame,
                          "Once this many timepoints have been tracked for a dataset, further "
                          "tracking passes for it are skipped -- conversion (and, in watch mode, "
                          "further scans) keep going normally, it's only the Mastodon step that "
                          "stops. Leave blank for no limit.").pack(side='left', padx=(6, 0))

        for _v in (self.mastodon_enabled_var, self.mastodon_compute_features_var,
                   self.mastodon_interpolate_gaps_var, self.mastodon_write_csv_var,
                   self.mastodon_write_log_var, self.mastodon_keep_params_json_var,
                   self.mastodon_max_timepoints_var, self.fiji_hide_window_var):
            _v.trace_add("write", self._save_mastodon_general_setting)

        ttk.Separator(tab, orient='horizontal').grid(row=9, column=0, columnspan=3, sticky='ew', pady=8)
        detector_header_frame = ttk.Frame(tab)
        detector_header_frame.grid(row=10, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(detector_header_frame, text="Detector:",
                  font=("TkDefaultFont", 9, "bold")).pack(side='left')
        _saved_detector = self._app_settings.get("mastodon_detector", {})
        self.mastodon_detector_type_var = tk.StringVar(
            value=_saved_detector.get("detectorTypeDisplay", "Advanced DoG"))
        detector_type_combo = ttk.Combobox(
            detector_header_frame, textvariable=self.mastodon_detector_type_var,
            values=[label for label, _json in _MASTODON_DETECTOR_TYPES],
            width=14, state="readonly")
        detector_type_combo.pack(side='left', padx=(8, 0))
        self._help_button(detector_header_frame,
                          "\"Advanced DoG\" is Mastodon's own built-in blob detector -- fast, "
                          "CPU-only, and what this tab has always used.\n\n"
                          "\"StarDist\" is a deep-learning detector added by the "
                          "mastodon-deep-lineage plugin (must be installed via Fiji's "
                          "Mastodon-DeepLineage update site). It segments actual object shapes "
                          "rather than fitting blobs, which can help on touching/irregular nuclei "
                          "-- at the cost of needing a Python environment (auto-installed on "
                          "first use, ~5.5GB, needs internet) and running much slower without a "
                          "GPU.").pack(side='left', padx=(6, 0))
        self.mastodon_detector_remember_var = tk.BooleanVar(value=bool(_saved_detector))
        ttk.Checkbutton(detector_header_frame, text="Remember",
                        variable=self.mastodon_detector_remember_var,
                        command=self._save_mastodon_detector_setting).pack(side='left', padx=(10, 0))

        # Both detectors' settings live in their own frame, in the SAME
        # cell (row=11) of `tab`; only one is ever actually grid()ed there
        # at a time (the other is grid_remove()d -- see
        # _update_mastodon_detector_frame for why plain tkraise() isn't
        # enough here), so switching the combobox above swaps the visible
        # settings without needing to renumber any row below this section
        # -- everything from the LAP Linker separator (row=15) on down is
        # unaffected by which detector is picked here.
        detector_settings_container = ttk.Frame(tab)
        detector_settings_container.grid(row=11, column=0, columnspan=3, sticky='w')

        dog_frame = ttk.Frame(detector_settings_container)
        stardist_frame = ttk.Frame(detector_settings_container)
        # Neither is grid()ed yet -- _update_mastodon_detector_frame(),
        # called once at the end of this section, places whichever one
        # matches the saved/default detector type.
        self._mastodon_dog_frame = dog_frame
        self._mastodon_stardist_frame = stardist_frame

        ttk.Label(dog_frame, text="Estimated diameter (\u00b5m):").grid(row=0, column=0, sticky='e', **pad)
        diameter_frame = ttk.Frame(dog_frame)
        diameter_frame.grid(row=0, column=1, columnspan=2, sticky='w', **pad)
        self.mastodon_diameter_var = tk.StringVar(value=_saved_detector.get("diameterUm", "10.0"))
        ttk.Entry(diameter_frame, textvariable=self.mastodon_diameter_var, width=10).pack(side='left')
        ttk.Button(diameter_frame, text="Check size in pixels...", width=18,
                   command=self._check_diameter_px).pack(side='left', padx=(10, 0))
        self.diameter_px_check_label_var = tk.StringVar(value="")
        self.diameter_px_check_label = ttk.Label(diameter_frame,
                                                   textvariable=self.diameter_px_check_label_var)
        self.diameter_px_check_label.pack(side='left', padx=(8, 0))
        self._help_button(diameter_frame,
                          "This diameter is a PHYSICAL size (micrometers) -- Mastodon converts "
                          "it to pixels itself using the dataset's own calibration, so it "
                          "doesn't need adjusting for XY downsampling or isotropic resampling: "
                          "downsampling scales the written pixel size up to match (see the \"?\" "
                          "next to \"XY downsampling\" on the Input/Output tab), so the same "
                          "micrometer value keeps meaning the same real-world size either way.\n\n"
                          "What downsampling CAN do, though, is leave too few actual pixels "
                          "across that size to detect reliably -- e.g. a 6 \u00b5m object sampled "
                          "at a 4 \u00b5m pixel size is barely 1-2 pixels across, which most blob "
                          "detectors (including this one) will simply miss. \"Check size in "
                          "pixels...\" reads the first ticked/queued file's calibration, applies "
                          "the CURRENT XY downsampling setting to it, and reports roughly how "
                          "many pixels across this diameter actually ends up being -- so you can "
                          "catch that kind of undersampling before running a whole tracking pass "
                          "and getting zero spots.\n\n"
                          "Isotropic resampling doesn't need separate handling here: it only "
                          "adds/removes Z slices to match whatever the XY pixel size already is "
                          "(interpolating, not losing information), it never makes XY sampling "
                          "coarser -- so it's checked too (as the Z figure below), but it isn't "
                          "something this diameter needs \"adapting\" for.\n\n"
                          "Only runs when clicked, using whatever this field and the "
                          "downsampling settings are set to at that moment.").pack(
            side='left', padx=(6, 0))
        # "Channel to track" (self.mastodon_channel_var) used to live here,
        # to the right of "Estimated diameter" -- it now lives near the top
        # of this tab, above "Stop tracking after", since it's important
        # enough to be prominent rather than tucked into the detector
        # section, and it applies to BOTH detectors (it's the base
        # SETUP/KEY_SETUP_ID key every detector shares). Still saved as
        # part of "mastodon_detector" below, though -- see where it's
        # created for its own trace_add.

        ttk.Label(dog_frame, text="Quality threshold:").grid(row=1, column=0, sticky='e', **pad)
        self.mastodon_quality_var = tk.StringVar(value=_saved_detector.get("qualityThreshold", "1000.0"))
        ttk.Entry(dog_frame, textvariable=self.mastodon_quality_var, width=10).grid(
            row=1, column=1, sticky='w', **pad)

        ttk.Label(dog_frame, text="Detect:").grid(row=2, column=0, sticky='e', **pad)
        self.mastodon_detect_var = tk.StringVar(value=_saved_detector.get("detect", "bright blobs"))
        ttk.Combobox(dog_frame, textvariable=self.mastodon_detect_var, values=["bright blobs", "dark blobs"],
                     width=12, state="readonly").grid(row=2, column=1, sticky='w', **pad)

        ttk.Label(dog_frame, text="Behavior:").grid(row=3, column=0, sticky='e', **pad)
        self.mastodon_behavior_var = tk.StringVar(value=_saved_detector.get("behavior", "Add"))
        ttk.Combobox(dog_frame, textvariable=self.mastodon_behavior_var,
                     values=["Add", "Replace", "Don't add", "Remove all"],
                     width=12, state="readonly").grid(row=3, column=1, sticky='w', **pad)

        ttk.Label(stardist_frame, text="Model:").grid(row=0, column=0, sticky='e', **pad)
        self.mastodon_stardist_model_var = tk.StringVar(
            value=_saved_detector.get("starDistModelDisplay", "Default Model (2D/3D)"))
        ttk.Combobox(stardist_frame, textvariable=self.mastodon_stardist_model_var,
                     values=[label for label, _enum in _STARDIST_MODELS],
                     width=34, state="readonly").grid(row=0, column=1, columnspan=2, sticky='w', **pad)

        ttk.Label(stardist_frame, text="Probability threshold:").grid(row=1, column=0, sticky='e', **pad)
        self.mastodon_stardist_prob_var = tk.StringVar(value=_saved_detector.get("starDistProbThreshold", "0.5"))
        ttk.Entry(stardist_frame, textvariable=self.mastodon_stardist_prob_var, width=10).grid(
            row=1, column=1, sticky='w', **pad)
        self._help_button(stardist_frame,
                          "Determines the number of object candidates that enter non-maximum "
                          "suppression. Higher values lead to fewer segmented objects, but will "
                          "likely avoid false positives. Range 0-1.").grid(row=1, column=2, sticky='w')

        ttk.Label(stardist_frame, text="Overlap threshold:").grid(row=2, column=0, sticky='e', **pad)
        self.mastodon_stardist_nms_var = tk.StringVar(value=_saved_detector.get("starDistNmsThreshold", "0.4"))
        ttk.Entry(stardist_frame, textvariable=self.mastodon_stardist_nms_var, width=10).grid(
            row=2, column=1, sticky='w', **pad)
        self._help_button(stardist_frame,
                          "Determines when two objects are considered the same during "
                          "non-maximum suppression. Higher values allow segmented objects to "
                          "overlap substantially. Range 0-1.").grid(row=2, column=2, sticky='w')

        ttk.Label(stardist_frame, text="Estimated diameter X-Y (pixels):").grid(row=3, column=0, sticky='e', **pad)
        self.mastodon_stardist_diam_xy_var = tk.StringVar(
            value=_saved_detector.get("starDistEstimatedDiameterXY", "30.0"))
        ttk.Entry(stardist_frame, textvariable=self.mastodon_stardist_diam_xy_var, width=10).grid(
            row=3, column=1, sticky='w', **pad)

        ttk.Label(stardist_frame, text="Estimated diameter Z (pixels):").grid(row=4, column=0, sticky='e', **pad)
        self.mastodon_stardist_diam_z_var = tk.StringVar(
            value=_saved_detector.get("starDistEstimatedDiameterZ", "10.0"))
        ttk.Entry(stardist_frame, textvariable=self.mastodon_stardist_diam_z_var, width=10).grid(
            row=4, column=1, sticky='w', **pad)
        self._help_button(stardist_frame,
                          "UNLIKE the DoG detector's \"Estimated diameter\" above, these two are "
                          "in PIXELS, not micrometers -- StarDist doesn't have access to the "
                          "dataset's physical calibration the way Mastodon's own detector does, "
                          "so there's no automatic conversion. If your pixel size is e.g. "
                          "0.5\u00b5m and you expect objects around 10\u00b5m across, enter 20, "
                          "not 10.\n\n"
                          "Ignored for 2D data (the Z field along with it). Leave blank, 0, or "
                          "-1 if you don't know -- StarDist will try to work without it, though "
                          "it works best with an estimate.").grid(row=4, column=2, sticky='w')

        # Saved (if the checkbox above is ticked) on every edit, not just
        # when the checkbox itself is clicked -- same reasoning as the Fiji
        # path field above.
        for _v in (self.mastodon_diameter_var, self.mastodon_quality_var,
                   self.mastodon_detect_var, self.mastodon_behavior_var,
                   self.mastodon_stardist_model_var, self.mastodon_stardist_prob_var,
                   self.mastodon_stardist_nms_var, self.mastodon_stardist_diam_xy_var,
                   self.mastodon_stardist_diam_z_var):
            _v.trace_add("write", self._save_mastodon_detector_setting)
        detector_type_combo.bind("<<ComboboxSelected>>", self._on_mastodon_detector_type_changed)
        self._update_mastodon_detector_frame()
        # self.mastodon_channel_var is created further up (near the top of
        # this tab, above "Stop tracking after") -- it got its own
        # trace_add right after it was created there, same effect.

        ttk.Separator(tab, orient='horizontal').grid(row=15, column=0, columnspan=3, sticky='ew', pady=8)
        linker_header_frame = ttk.Frame(tab)
        linker_header_frame.grid(row=16, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(linker_header_frame, text="LAP Linker:", font=("TkDefaultFont", 9, "bold")).pack(side='left')
        _saved_linker = self._app_settings.get("mastodon_linker", {})
        self.mastodon_linker_remember_var = tk.BooleanVar(value=bool(_saved_linker))
        ttk.Checkbutton(linker_header_frame, text="Remember",
                        variable=self.mastodon_linker_remember_var,
                        command=self._save_mastodon_linker_setting).pack(side='left', padx=(10, 0))

        ttk.Label(tab, text="Frame-to-frame max distance (\u00b5m):").grid(row=17, column=0, sticky='e', **pad)
        self.mastodon_linking_dist_var = tk.StringVar(value=_saved_linker.get("linkingMaxDistanceUm", "15.0"))
        ttk.Entry(tab, textvariable=self.mastodon_linking_dist_var, width=10).grid(
            row=17, column=1, sticky='w', **pad)

        self.mastodon_gap_closing_var = tk.BooleanVar(value=_saved_linker.get("allowGapClosing", True))
        ttk.Checkbutton(tab, text="Allow gap-closing", variable=self.mastodon_gap_closing_var).grid(
            row=18, column=1, sticky='w', **pad)
        ttk.Label(tab, text="Gap-closing max distance (\u00b5m):").grid(row=19, column=0, sticky='e', **pad)
        self.mastodon_gap_dist_var = tk.StringVar(value=_saved_linker.get("gapClosingMaxDistanceUm", "15.0"))
        ttk.Entry(tab, textvariable=self.mastodon_gap_dist_var, width=10).grid(row=19, column=1, sticky='w', **pad)
        ttk.Label(tab, text="Max frame gap:").grid(row=20, column=0, sticky='e', **pad)
        self.mastodon_max_frame_gap_var = tk.StringVar(value=_saved_linker.get("maxFrameGap", "2"))
        ttk.Spinbox(tab, from_=1, to=50, textvariable=self.mastodon_max_frame_gap_var, width=6).grid(
            row=20, column=1, sticky='w', **pad)

        self.mastodon_splitting_var = tk.BooleanVar(value=_saved_linker.get("allowTrackSplitting", False))
        ttk.Checkbutton(tab, text="Allow track division (splitting)",
                        variable=self.mastodon_splitting_var).grid(row=21, column=1, sticky='w', **pad)
        ttk.Label(tab, text="Splitting max distance (\u00b5m):").grid(row=22, column=0, sticky='e', **pad)
        self.mastodon_splitting_dist_var = tk.StringVar(value=_saved_linker.get("splittingMaxDistanceUm", "15.0"))
        ttk.Entry(tab, textvariable=self.mastodon_splitting_dist_var, width=10).grid(
            row=22, column=1, sticky='w', **pad)

        self.mastodon_merging_var = tk.BooleanVar(value=_saved_linker.get("allowTrackMerging", False))
        ttk.Checkbutton(tab, text="Allow track fusion (merging)",
                        variable=self.mastodon_merging_var).grid(row=23, column=1, sticky='w', **pad)
        ttk.Label(tab, text="Merging max distance (\u00b5m):").grid(row=24, column=0, sticky='e', **pad)
        self.mastodon_merging_dist_var = tk.StringVar(value=_saved_linker.get("mergingMaxDistanceUm", "15.0"))
        ttk.Entry(tab, textvariable=self.mastodon_merging_dist_var, width=10).grid(
            row=24, column=1, sticky='w', **pad)
        ttk.Label(tab, text="(Feature penalties are left at their defaults -- not exposed here.)",
                  foreground="#555").grid(row=25, column=0, columnspan=3, sticky='w', **pad)
        for _v in (self.mastodon_linking_dist_var, self.mastodon_gap_closing_var, self.mastodon_gap_dist_var,
                   self.mastodon_max_frame_gap_var, self.mastodon_splitting_var, self.mastodon_splitting_dist_var,
                   self.mastodon_merging_var, self.mastodon_merging_dist_var):
            _v.trace_add("write", self._save_mastodon_linker_setting)

        ttk.Separator(tab, orient='horizontal').grid(row=26, column=0, columnspan=3, sticky='ew', pady=8)
        crop_header_frame = ttk.Frame(tab)
        crop_header_frame.grid(row=27, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(crop_header_frame, text="Longest-track crop:",
                  font=("TkDefaultFont", 9, "bold")).pack(side='left')
        _saved_crop = self._app_settings.get("mastodon_crop", {})
        self.mastodon_crop_remember_var = tk.BooleanVar(value=bool(_saved_crop))
        ttk.Checkbutton(crop_header_frame, text="Remember",
                        variable=self.mastodon_crop_remember_var,
                        command=self._save_mastodon_crop_setting).pack(side='left', padx=(10, 0))

        self.mastodon_crop_enabled_var = tk.BooleanVar(value=_saved_crop.get("enabled", False))
        ttk.Checkbutton(tab, text="After each tracking pass, crop a fixed-size box around the "
                                   "longest track", variable=self.mastodon_crop_enabled_var).grid(
            row=28, column=0, columnspan=3, sticky='w', **pad)

        def _on_crop_enabled_change(*_args):
            # The crop step reads its coordinates from the CSV export -- it
            # can't work without it. Co-ticking CSV export the moment crop
            # is turned on (rather than just erroring at gather-time) means
            # there's no state where crop is on but CSV isn't; the CSV
            # checkbox is also greyed out for as long as crop stays on, so
            # it can't be independently unticked back into that broken state.
            if self.mastodon_crop_enabled_var.get():
                self.mastodon_write_csv_var.set(True)
                self.mastodon_write_csv_checkbox.configure(state='disabled')
            else:
                self.mastodon_write_csv_checkbox.configure(state='normal')
        self.mastodon_crop_enabled_var.trace_add("write", _on_crop_enabled_change)
        # Restores the CSV co-tick/lock immediately if crop was remembered
        # as already enabled, rather than waiting for the user to toggle it.
        _on_crop_enabled_change()

        crop_size_frame = ttk.Frame(tab)
        crop_size_frame.grid(row=29, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(crop_size_frame, text="Box size XY (voxels):").pack(side='left')
        self.mastodon_crop_size_xy_var = tk.StringVar(value=_saved_crop.get("box_size_xy", "300"))
        ttk.Spinbox(crop_size_frame, from_=2, to=5000, textvariable=self.mastodon_crop_size_xy_var,
                    width=6).pack(side='left', padx=(4, 0))
        ttk.Label(crop_size_frame, text="Z (voxels):").pack(side='left', padx=(10, 0))
        self.mastodon_crop_size_z_var = tk.StringVar(value=_saved_crop.get("box_size_z", "30"))
        self.mastodon_crop_size_z_spinbox = ttk.Spinbox(
            crop_size_frame, from_=2, to=5000, textvariable=self.mastodon_crop_size_z_var, width=6)
        self.mastodon_crop_size_z_spinbox.pack(side='left', padx=(4, 0))

        self.crop_z_file_var = tk.StringVar()
        self.crop_z_file_combo = ttk.Combobox(crop_size_frame, textvariable=self.crop_z_file_var,
                                               values=[], state="readonly", width=16)
        self.crop_z_file_combo.pack(side='left', padx=(10, 0))
        self.crop_z_calc_btn = ttk.Button(crop_size_frame, text="<", width=2,
                                           command=self._calc_crop_z_from_xy)
        self.crop_z_calc_btn.pack(side='left', padx=(2, 0))
        self._help_button(crop_size_frame,
                          "Calculates \"Z (voxels)\" FROM \"Box size XY (voxels)\": picks a "
                          "whole number of Z slices that covers roughly the same PHYSICAL "
                          "distance as the XY box does, using the X pixel size and Z step from "
                          "the file picked in the dropdown to its left (defaults to the first "
                          "ticked/queued file if none is picked). For example, an X/Y pixel size "
                          "of 0.108333 \u00b5m and a Z step of 2.5 \u00b5m turn a 300\u00d7300 "
                          "XY box into 13 Z slices (300 \u00d7 0.108333 \u00f7 2.5, rounded).\n\n"
                          "Only runs when clicked, using whatever \"Box size XY (voxels)\" is set "
                          "to at that moment -- it does NOT keep recalculating as that field is "
                          "edited afterward. Change the XY box size, then click this again to "
                          "refresh \"Z (voxels)\" to match.\n\n"
                          "Reads the file's metadata fresh each time it's clicked (can take a "
                          "moment on a large/remote file). Only sets a starting point -- \"Z "
                          "(voxels)\" can still be edited by hand afterward.").pack(side='left', padx=(6, 0))

        self.mastodon_crop_z_auto_var = tk.BooleanVar(value=_saved_crop.get("z_auto", False))
        ttk.Checkbutton(crop_size_frame, text="Auto (full Z range)",
                        variable=self.mastodon_crop_z_auto_var).pack(side='left', padx=(6, 0))

        def _on_crop_z_auto_change(*_args):
            state = 'disabled' if self.mastodon_crop_z_auto_var.get() else 'normal'
            self.mastodon_crop_size_z_spinbox.configure(state=state)
            self.crop_z_file_combo.configure(state='disabled' if state == 'disabled' else 'readonly')
            self.crop_z_calc_btn.configure(state=state)
        self.mastodon_crop_z_auto_var.trace_add("write", _on_crop_z_auto_change)
        _on_crop_z_auto_change()

        self._help_button(crop_size_frame,
                          "Finds the track that spans the most timepoints (re-checked after every "
                          "pass, since which track is longest can change as more gets tracked -- "
                          "see \"If multiple longest tracks tie\" below for what happens when more "
                          "than one is tied for longest), and for every timepoint that track has a "
                          "spot at, crops a box out of each selected channel below, centered "
                          "exactly on that spot -- so the tracked object stays centered in every "
                          "frame of the output even as it drifts (unless \"Keep box within original "
                          "volume\" below is ticked). The SAME track and timepoints are used for "
                          "every channel; only which channel's pixel data gets cropped differs.\n\n"
                          "XY and Z have separate sizes on purpose: typical microscopy data has a "
                          "much smaller native Z-extent than X/Y, so one size for all three would "
                          "either pad Z out to mostly zeros (if sized for a generous X/Y view) or "
                          "crop X/Y far tighter than intended (if sized to match Z). A TIFF's page "
                          "count is timepoints \u00d7 Z-slices, so an oversized Z here is also what "
                          "makes a crop slow to open in Fiji -- if that happens, this is the "
                          "number to bring down.\n\n"
                          "\"Auto\" for Z always uses the dataset's complete native Z range instead "
                          "of a fixed size -- no guessing a Z number, and (since it always covers "
                          "everything there is) never any Z padding either, no matter how the "
                          "track drifts.\n\n"
                          "Needs \"CSV export\" above turned on -- that's where the tracked "
                          "coordinates come from.").pack(side='left', padx=(6, 0))

        crop_clamp_frame = ttk.Frame(tab)
        crop_clamp_frame.grid(row=30, column=0, columnspan=3, sticky='w', **pad)
        self.mastodon_crop_clamp_var = tk.BooleanVar(value=_saved_crop.get("clamp", False))
        ttk.Checkbutton(crop_clamp_frame, text="Keep box within original volume (avoid black "
                                                "padding near edges)",
                        variable=self.mastodon_crop_clamp_var).pack(side='left')
        self._help_button(crop_clamp_frame,
                          "By default the box is always centered exactly on the tracked spot, "
                          "even if that pushes part of it outside the original volume -- the "
                          "part that falls outside shows up as black/empty in the output. If the "
                          "track wanders enough (in X, Y, or Z) that this eats a large fraction "
                          "of the crop, ticking this shifts the box instead to stay fully inside "
                          "the original volume whenever it can fit -- trading exact centering "
                          "near an edge for guaranteed real data with no padding.\n\n"
                          "Z with \"Auto\" above is unaffected by this setting either way -- a "
                          "box the size of the whole Z range only ever fits one place, so it's "
                          "already always fully real data.").pack(side='left', padx=(6, 0))

        crop_channels_frame = ttk.Frame(tab)
        crop_channels_frame.grid(row=31, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(crop_channels_frame, text="Output channels:").pack(side='left')
        self.mastodon_crop_channels_var = tk.StringVar(value=_saved_crop.get("channels", ""))
        ttk.Entry(crop_channels_frame, textvariable=self.mastodon_crop_channels_var,
                  width=14).pack(side='left', padx=(4, 0))
        ttk.Label(crop_channels_frame, text="(blank = all channels)",
                  foreground="#555").pack(side='left', padx=(6, 0))
        self._help_button(crop_channels_frame,
                          "Which channel(s) (BDV/BigStitcher \"setup\", 0-indexed) to crop -- "
                          "one output file per channel listed, all cropped from the exact same "
                          "track/timepoints. Leave blank to crop every channel the dataset has.\n\n"
                          "Same syntax as the Timepoints field on the Calibration & ROI tab: a "
                          "single index (\"1\"), a range (\"0-2\"), or a comma-separated mix "
                          "(\"0-2,5\"). Doesn't need to match the channel used for tracking -- "
                          "e.g. track on a nuclear channel but crop out a membrane channel "
                          "too.").pack(side='left', padx=(6, 0))

        crop_combine_frame = ttk.Frame(tab)
        crop_combine_frame.grid(row=32, column=0, columnspan=3, sticky='w', **pad)
        self.mastodon_crop_combine_var = tk.BooleanVar(value=_saved_crop.get("combine_channels", False))
        ttk.Checkbutton(crop_combine_frame, text="Combine channels into one file",
                        variable=self.mastodon_crop_combine_var).pack(side='left')
        self._help_button(crop_combine_frame,
                          "When more than one channel is selected above, write them all into a "
                          "SINGLE output instead of one file per channel -- a multi-channel TIFF "
                          "hyperstack, or for OME-Zarr a single .ome.zarr (with one companion "
                          ".xml) holding one BDV \"setup\" per channel, same as how a normal "
                          "multi-channel conversion looks. Off by default (one file per channel, "
                          "matching earlier behavior). If the selected channels don't have data "
                          "at the exact same timepoints for this track, that combined output is "
                          "skipped with a message in the log instead of silently misaligning "
                          "channels. Only affects the normal (non-MIP) output -- see \"Write a "
                          "maximum intensity projection\" below, which always combines channels "
                          "regardless of this.").pack(side='left', padx=(6, 0))

        crop_mip_frame = ttk.Frame(tab)
        crop_mip_frame.grid(row=33, column=0, columnspan=3, sticky='w', **pad)
        self.mastodon_crop_mip_var = tk.BooleanVar(value=_saved_crop.get("mip", False))
        ttk.Checkbutton(crop_mip_frame, text="Write a maximum intensity projection (MIP)",
                        variable=self.mastodon_crop_mip_var).pack(side='left')
        self._help_button(crop_mip_frame,
                          "Writes an ADDITIONAL max-intensity-projected output next to the normal "
                          "one -- same name with \"_MIP\" added -- collapsed to a flat 2D-over-time "
                          "(X/Y only) stack instead of a 3D-over-time one. This is on top of, not "
                          "instead of, the full (box_size_z, box_size_xy, box_size_xy) volume, "
                          "which is always written either way.\n\n"
                          "The MIP output is deliberately simple and always the same shape, "
                          "regardless of \"Combine channels\" or \"Save each timepoint as an "
                          "individual file\" below: always ONE file, always every selected channel "
                          "combined into it, always every timepoint in a single multi-timepoint "
                          "stack (never split into a per-timepoint subfolder). It's meant as a "
                          "lightweight overview, not something that multiplies into many files the "
                          "way the full volume can.").pack(side='left', padx=(6, 0))

        crop_mip_of_mip_frame = ttk.Frame(tab)
        crop_mip_of_mip_frame.grid(row=34, column=0, columnspan=3, sticky='w', padx=(24, 4), pady=(0, 4))
        self.mastodon_crop_mip_of_mip_var = tk.BooleanVar(value=_saved_crop.get("mip_of_mip", False))
        self.mastodon_crop_mip_of_mip_checkbox = ttk.Checkbutton(
            crop_mip_of_mip_frame, text="MIP of MIPs (\"_MIP-of-MIP\")",
            variable=self.mastodon_crop_mip_of_mip_var)
        self.mastodon_crop_mip_of_mip_checkbox.pack(side='left')
        self._help_button(crop_mip_of_mip_frame,
                          "Needs \"Write a maximum intensity projection\" above -- greyed out "
                          "without it, since there'd be no MIP to derive this from. Writes a "
                          "SECOND additional output right next to the MIP (same name with "
                          "\"_MIP-of-MIP\" added): the MIP above collapses Z per timepoint, this "
                          "collapses the remaining TIME axis too, the same way (max intensity) -- "
                          "so the result is a single flat frame showing the highest intensity ever "
                          "seen at each pixel across the WHOLE tracked sequence, not just one "
                          "instant. Useful as an at-a-glance summary of everywhere a moving object "
                          "swept through over the whole recording. Cheap -- derived from the MIP "
                          "already in memory, no extra reads.").pack(side='left', padx=(6, 0))

        def _on_crop_mip_change(*_args):
            state = 'normal' if self.mastodon_crop_mip_var.get() else 'disabled'
            self.mastodon_crop_mip_of_mip_checkbox.configure(state=state)
            if state == 'disabled':
                self.mastodon_crop_mip_of_mip_var.set(False)
        self.mastodon_crop_mip_var.trace_add("write", _on_crop_mip_change)
        _on_crop_mip_change()

        crop_tie_frame = ttk.Frame(tab)
        crop_tie_frame.grid(row=35, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(crop_tie_frame, text="If multiple longest tracks tie:").pack(side='left')
        self.mastodon_crop_tie_break_var = tk.StringVar(
            value=_saved_crop.get("tie_break_label", "Pick one"))
        ttk.Combobox(crop_tie_frame, textvariable=self.mastodon_crop_tie_break_var,
                     values=["Pick one", "Crop all"], width=10, state="readonly").pack(
            side='left', padx=(4, 0))
        ttk.Label(crop_tie_frame, text="Max tracks:").pack(side='left', padx=(16, 0))
        self.mastodon_crop_max_tracks_var = tk.StringVar(
            value=str(_saved_crop.get("max_tracks", 0)))
        ttk.Spinbox(crop_tie_frame, from_=0, to=100000, width=6,
                    textvariable=self.mastodon_crop_max_tracks_var).pack(side='left', padx=(4, 0))
        self._help_button(crop_tie_frame,
                          "\"Longest track\" means the track spanning the most timepoints -- more "
                          "than one track can tie for that. \"Pick one\" (default) always uses "
                          "the same one, deterministically: the lowest TrackID among the tied "
                          "tracks, so re-running never silently jumps to a different track just "
                          "because of, e.g., dict ordering. \"Crop all\" instead produces a "
                          "separate output for every tied-longest track (filenames get a "
                          "\"_track<N>\" part to tell them apart).\n\n"
                          "\"Max tracks\" only matters with \"Crop all\" -- caps how many of the "
                          "tied-longest tracks actually get cropped (lowest TrackID first, same "
                          "as \"Crop all\" already orders them), for datasets where a large number "
                          "of tracks happen to tie and cropping every single one isn't wanted. "
                          "0 (default) means no cap -- every tied track gets "
                          "cropped.").pack(side='left', padx=(6, 0))

        crop_split_frame = ttk.Frame(tab)
        crop_split_frame.grid(row=36, column=0, columnspan=3, sticky='w', **pad)
        self.mastodon_crop_split_var = tk.BooleanVar(value=_saved_crop.get("split_timepoints", False))
        ttk.Checkbutton(crop_split_frame, text="Save each timepoint as an individual file "
                                                "(subfolder per track)",
                        variable=self.mastodon_crop_split_var).pack(side='left')
        self._help_button(crop_split_frame,
                          "Instead of one multi-timepoint file, writes one file PER TIMEPOINT -- "
                          "useful for tools/pipelines that expect a single volume per file rather "
                          "than a T-stack, or for browsing individual timepoints directly in a "
                          "file manager. Files land in a \"track<N>\" subfolder next to the "
                          ".mastodon project (e.g. \"track5/\"), named with the ORIGINAL dataset's "
                          "timepoint number (e.g. \"..._t0012.tif\"), not a recount from zero -- so "
                          "they stay traceable back to the source timelapse even across a track "
                          "with gaps. \"Combine channels\" above still applies per timepoint (each "
                          "file is still multi-channel if that's ticked). Doesn't apply to \"Write "
                          "a maximum intensity projection\" above -- the MIP output is always "
                          "a single file, never split into a subfolder.").pack(side='left', padx=(6, 0))

        # "Output format" -- lives here, right below "Save each timepoint as
        # an individual file", rather than up next to the box-size fields.
        output_format_frame = ttk.Frame(tab)
        output_format_frame.grid(row=37, column=0, columnspan=3, sticky='w', **pad)
        ttk.Label(output_format_frame, text="Output format:").pack(side='left')
        self.mastodon_crop_format_var = tk.StringVar(value=_saved_crop.get("format", "TIFF"))
        ttk.Combobox(output_format_frame, textvariable=self.mastodon_crop_format_var,
                     values=["OME-Zarr", "TIFF"], width=9, state="readonly").pack(
            side='left', padx=(4, 0))
        self._help_button(output_format_frame,
                          "Which container format the longest-track crop is written in. Written "
                          "next to the .mastodon project as "
                          "<name>_ch<N>_longest_track_crop.ome.zarr or .tif (one file per "
                          "channel unless \"Combine channels\" above is ticked), overwritten "
                          "fresh each pass (it always reflects the current longest track, which "
                          "may not be the same track as last time).").pack(side='left', padx=(6, 0))

        # Saved (if the checkbox above is ticked) on every edit, same pattern
        # as the detector/linker settings above.
        for _v in (self.mastodon_crop_enabled_var, self.mastodon_crop_size_xy_var,
                   self.mastodon_crop_size_z_var, self.mastodon_crop_z_auto_var,
                   self.mastodon_crop_clamp_var, self.mastodon_crop_format_var,
                   self.mastodon_crop_channels_var, self.mastodon_crop_combine_var,
                   self.mastodon_crop_mip_var, self.mastodon_crop_mip_of_mip_var,
                   self.mastodon_crop_tie_break_var,
                   self.mastodon_crop_max_tracks_var, self.mastodon_crop_split_var):
            _v.trace_add("write", self._save_mastodon_crop_setting)

        crop_progress_frame = ttk.Frame(tab)
        crop_progress_frame.grid(row=38, column=0, columnspan=3, sticky='ew', **pad)
        tab.columnconfigure(1, weight=1)
        self.crop_progress_label_var = tk.StringVar(value="")
        self.crop_progress_label = ttk.Label(crop_progress_frame, textvariable=self.crop_progress_label_var)
        self.crop_progress_label.pack(side='left')
        self.crop_progress_bar = ttk.Progressbar(crop_progress_frame, orient='horizontal',
                                                  mode='determinate', maximum=1, value=0)
        # Not packed/gridded yet -- _update_crop_progress_ui shows it (via
        # pack) only while at least one crop is actually running, and hides
        # it again once none are, so it doesn't sit there empty the rest
        # of the time. Placed here, at the bottom of the crop settings
        # section (rather than down by "Run Mastodon Now"), since a crop
        # can also be triggered automatically after a Watch Folder pass --
        # this way its progress shows up right where the settings that
        # shape it live, regardless of what triggered it.

        ttk.Separator(tab, orient='horizontal').grid(row=39, column=0, columnspan=3, sticky='ew', pady=8)
        ttk.Label(tab, text="Run Mastodon tracking directly on an existing .ome.zarr/.xml, using "
                             "the settings above -- doesn't require running a conversion first.",
                  foreground="#555", wraplength=680, justify='left').grid(
            row=40, column=0, columnspan=3, sticky='w', **pad)

        ttk.Label(tab, text="Existing .xml:").grid(row=41, column=0, sticky='e', **pad)
        manual_xml_frame = ttk.Frame(tab)
        manual_xml_frame.grid(row=41, column=1, columnspan=2, sticky='ew', **pad)
        self.mastodon_manual_xml_var = tk.StringVar()
        self.mastodon_manual_xml_entry = ttk.Entry(manual_xml_frame, textvariable=self.mastodon_manual_xml_var)
        self.mastodon_manual_xml_entry.pack(side='left', fill='x', expand=True)
        self.mastodon_manual_xml_browse_btn = ttk.Button(manual_xml_frame, text="Browse...",
                                                          command=self._browse_mastodon_manual_xml)
        self.mastodon_manual_xml_browse_btn.pack(side='left', padx=(4, 0))

        run_now_all_frame = ttk.Frame(tab)
        run_now_all_frame.grid(row=42, column=0, columnspan=3, sticky='w', **pad)
        self.mastodon_run_now_all_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(run_now_all_frame, text="Instead, run on every ticked file in the input "
                                                  "queue whose output already exists",
                        variable=self.mastodon_run_now_all_var).pack(side='left')
        ttk.Label(run_now_all_frame, text="Max parallel:").pack(side='left', padx=(16, 0))
        self.mastodon_run_now_all_parallel_var = tk.StringVar(
            value=str(self._app_settings.get("mastodon_run_now_all_parallel", 1)))
        ttk.Spinbox(run_now_all_frame, from_=1, to=32, width=4,
                    textvariable=self.mastodon_run_now_all_parallel_var,
                    command=self._save_run_now_all_parallel_setting).pack(side='left', padx=(4, 0))
        self.mastodon_run_now_all_parallel_var.trace_add(
            "write", lambda *_a: self._save_run_now_all_parallel_setting())
        self._help_button(run_now_all_frame,
                          "Ignores \"Existing .xml\" above and instead goes through every file "
                          "currently ticked in the \"1. Input / Output\" queue: for each one whose "
                          ".ome.zarr + .xml have already been produced by a previous conversion, "
                          "runs one Mastodon tracking pass on it (same detector/linker/crop "
                          "settings as above). A ticked file whose output doesn't exist yet (not "
                          "converted, or conversion still in progress) is skipped with a note in "
                          "the log -- this never triggers a conversion itself. Useful for catching "
                          "up tracking on a batch of files converted earlier (e.g. before this "
                          "feature existed, or with tracking left off at the time), without "
                          "picking each .xml by hand.\n\n"
                          "\"Max parallel\" caps how many of those files can have a Fiji tracking "
                          "pass running AT ONCE -- 1 (default) runs them one at a time, exactly as "
                          "before. Each pass launches its own full Fiji/JVM process, so raising "
                          "this trades machine load (CPU/RAM -- each running pass needs its own "
                          "share, on top of whatever \"Parallel worker processes\" is already using "
                          "for conversion) for finishing the whole batch sooner. The Stop Tracking "
                          "button below stops every currently-running pass in the batch and skips "
                          "the rest.").pack(side='left', padx=(6, 0))

        def _on_run_now_all_change(*_args):
            state = 'disabled' if self.mastodon_run_now_all_var.get() else 'normal'
            self.mastodon_manual_xml_entry.configure(state=state)
            self.mastodon_manual_xml_browse_btn.configure(state=state)
        self.mastodon_run_now_all_var.trace_add("write", _on_run_now_all_change)

        run_now_frame = ttk.Frame(tab)
        run_now_frame.grid(row=43, column=1, sticky='w', **pad)
        self.run_mastodon_now_btn = ttk.Button(run_now_frame, text="Run Mastodon Now",
                                                command=self._run_mastodon_now)
        self.run_mastodon_now_btn.pack(side='left')
        self._help_button(run_now_frame,
                          "Starts one Mastodon tracking pass on the .xml above right now (or, if "
                          "the checkbox above is ticked, on every ticked queue file whose output "
                          "already exists), using the detector/linker/crop settings configured on "
                          "this tab -- exactly what would normally run automatically after a "
                          "conversion, just triggered directly instead. Doesn't require the "
                          "\"Track new timepoints...\" checkbox at the top of this tab to be "
                          "ticked. Useful for an .ome.zarr you already converted (e.g. before "
                          "this feature existed, or converted elsewhere) that hasn't been tracked "
                          "yet.\n\n"
                          "Runs in the background -- use the Stop Tracking button (bottom of the "
                          "window) to cancel it early.").pack(side='left', padx=(6, 0))

        self.regenerate_csv_btn = ttk.Button(run_now_frame, text="Regenerate CSV",
                                              command=self._regenerate_csv_clicked)
        self.regenerate_csv_btn.pack(side='left', padx=(20, 0))
        self._help_button(run_now_frame,
                          "For when the .mastodon project has changed since its CSV was last "
                          "written -- most often after fixing a track by hand directly in "
                          "Mastodon's own GUI. Rewrites the CSV completely fresh from whatever's "
                          "currently in the project, honoring \"Compute features after "
                          "tracking\" above (recomputes features first if that's ticked, "
                          "otherwise leaves the CSV's feature columns blank) and \"Interpolate "
                          "missing spots\" (re-fills gap-closing gaps against the refreshed "
                          "data), exactly like a normal tracking pass would -- it just never "
                          "attempts detection/linking, only ever a rewrite of the CSV from "
                          "what's already there.\n\n"
                          "Same target selection as \"Run Mastodon Now\" (the .xml above, or "
                          "every ticked queue file if the checkbox above is ticked). If the "
                          "longest-track crop is also enabled, it re-runs automatically "
                          "afterward using the refreshed CSV, same as after any other tracking "
                          "pass. Does nothing for a file that has no .mastodon project yet -- "
                          "run a normal tracking pass on it first.").pack(side='left', padx=(6, 0))

    def _browse_mastodon_manual_xml(self):
        path = filedialog.askopenfilename(
            title="Select an existing BigDataViewer/BigStitcher .xml",
            filetypes=[("BigDataViewer XML", "*.xml"), ("All files", "*.*")])
        if path:
            self.mastodon_manual_xml_var.set(path)

    def _run_mastodon_now(self, extra_settings=None, action_label="Manually starting Mastodon tracking on"):
        if self.mastodon_run_now_all_var.get():
            self._run_mastodon_now_all(extra_settings=extra_settings, action_label=action_label)
            return
        path_str = self.mastodon_manual_xml_var.get().strip()
        if not path_str:
            messagebox.showerror("No file", "Pick an existing .xml file first (Mastodon Tracking tab).")
            return
        xml_path = Path(path_str)
        if not xml_path.is_file():
            messagebox.showerror("Not found", f"{xml_path} does not exist.")
            return
        settings, err = self._gather_mastodon_options(force=True)
        if err:
            messagebox.showerror("Invalid settings", err)
            return
        if extra_settings:
            settings.update(extra_settings)
        key = str(xml_path)
        with self._mastodon_active_xml_paths_lock:
            if key in self._mastodon_active_xml_paths:
                messagebox.showinfo("Already running",
                                     f"{xml_path.name} already has a Mastodon tracking pass "
                                     f"running (from watching or an earlier Run Now click).")
                return
            self._mastodon_active_xml_paths.add(key)
        self.run_mastodon_now_btn.configure(state='disabled')
        self._log(f"=== {action_label} {xml_path.name} ===")
        threading.Thread(target=self._run_mastodon_now_thread, args=(xml_path, settings),
                          daemon=True).start()

    def _run_mastodon_now_thread(self, xml_path, settings):
        try:
            self._track_with_mastodon(xml_path, settings)
        except Exception:
            self._log(f"ERROR running Mastodon tracking for {xml_path.name}:\n" + traceback.format_exc())
        finally:
            with self._mastodon_active_xml_paths_lock:
                self._mastodon_active_xml_paths.discard(str(xml_path))
            self.after(0, lambda: self.run_mastodon_now_btn.configure(state='normal'))

    def _save_run_now_all_parallel_setting(self):
        try:
            n = max(1, int(self.mastodon_run_now_all_parallel_var.get()))
        except ValueError:
            return
        self._app_settings["mastodon_run_now_all_parallel"] = n

    def _run_mastodon_now_all(self, extra_settings=None, action_label="Manually starting Mastodon tracking on"):
        """The "run on every ticked file whose output already exists"
        variant of _run_mastodon_now -- resolves each ticked input-queue
        entry to its (zarr_path, xml_path) pair the exact same way the
        main conversion does (_target_output_paths, same output-dir/
        subfolder settings), keeps only the ones where both already exist
        on disk, and hands the resulting xml_path list to
        _run_mastodon_now_all_thread to process -- up to "Max parallel" of
        them with a Fiji tracking pass running at once."""
        ticked = self._ticked_inputs()
        if not ticked:
            messagebox.showinfo("Nothing ticked", "No files are ticked in the \"1. Input / Output\" "
                                                    "queue.")
            return
        output_dir = self.output_dir_var.get().strip() or None
        subfolder = self.subfolder_var.get()
        xml_paths = []
        skipped_not_converted = 0
        for entry in ticked:
            target = _decode_queue_entry(entry)
            try:
                found_xmls = _target_output_xmls(target, output_dir, subfolder)
            except Exception:
                self._log(f"Mastodon (run all): couldn't resolve the output path for "
                          f"{_decode_queue_entry(entry).name}:\n" + traceback.format_exc())
                continue
            if found_xmls:
                xml_paths.extend(found_xmls)
            else:
                skipped_not_converted += 1
        if not xml_paths:
            messagebox.showinfo("Nothing to track", f"None of the {len(ticked)} ticked file(s) have "
                                                      f"a converted .ome.zarr + .xml yet.")
            return
        settings, err = self._gather_mastodon_options(force=True)
        if err:
            messagebox.showerror("Invalid settings", err)
            return
        if extra_settings:
            settings.update(extra_settings)
        try:
            parallel = max(1, int(self.mastodon_run_now_all_parallel_var.get()))
        except ValueError:
            parallel = 1
        self._mastodon_run_now_all_stop_event.clear()
        self.run_mastodon_now_btn.configure(state='disabled')
        note = (f" ({skipped_not_converted} ticked file(s) skipped -- not converted yet)"
                if skipped_not_converted else "")
        parallel_note = f", up to {parallel} at once" if parallel > 1 else ""
        self._log(f"=== {action_label} {len(xml_paths)} already-converted "
                  f"file(s){parallel_note}{note} ===")
        threading.Thread(target=self._run_mastodon_now_all_thread, args=(xml_paths, settings, parallel),
                          daemon=True).start()

    def _run_mastodon_now_all_thread(self, xml_paths, settings, parallel):
        """Runs _track_with_mastodon on xml_paths, with up to `parallel` of
        them actively running at once (1 = one at a time, exactly the
        original behavior). Skips (rather than waits for) any xml_path
        already active from elsewhere (the watch loop, or an overlapping
        manual run), same guard _run_mastodon_now itself uses. Stops
        submitting any file not already started as soon as
        _mastodon_run_now_all_stop_event is set (Stop Tracking / Stop) --
        already-running passes finish (or get killed directly by that same
        button, same as any other tracking pass) rather than being cut off
        mid-file."""
        n = len(xml_paths)

        def _run_one(xml_path):
            key = str(xml_path)
            with self._mastodon_active_xml_paths_lock:
                if key in self._mastodon_active_xml_paths:
                    self._log(f"Mastodon (run all): {xml_path.name} already has a tracking pass "
                              f"running elsewhere -- skipping it this round.")
                    return
                self._mastodon_active_xml_paths.add(key)
            try:
                self._track_with_mastodon(xml_path, settings)
            except Exception:
                self._log(f"ERROR running Mastodon tracking for {xml_path.name}:\n" +
                          traceback.format_exc())
            finally:
                with self._mastodon_active_xml_paths_lock:
                    self._mastodon_active_xml_paths.discard(key)

        try:
            if parallel <= 1:
                for i, xml_path in enumerate(xml_paths):
                    if self._mastodon_run_now_all_stop_event.is_set():
                        self._log(f"Mastodon (run all): stopped -- not starting the remaining "
                                  f"{n - i} file(s).")
                        break
                    _run_one(xml_path)
                else:
                    self._log("=== Mastodon (run all): finished the batch ===")
            else:
                with ThreadPoolExecutor(max_workers=parallel) as executor:
                    futures = []
                    for xml_path in xml_paths:
                        if self._mastodon_run_now_all_stop_event.is_set():
                            self._log(f"Mastodon (run all): stopped -- not starting the remaining "
                                      f"{n - len(futures)} file(s).")
                            break
                        futures.append(executor.submit(_run_one, xml_path))
                    for fut in futures:
                        fut.result()  # _run_one already catches/logs its own errors
                    if not self._mastodon_run_now_all_stop_event.is_set():
                        self._log("=== Mastodon (run all): finished the batch ===")
        finally:
            self.after(0, lambda: self.run_mastodon_now_btn.configure(state='normal'))

    def _regenerate_csv_clicked(self):
        """The "Regenerate CSV" button next to "Compute features after
        tracking" -- goes through the exact same target selection (single
        "Existing .xml" or every ticked queue file, per "Instead, run on
        every ticked file...") and thread/state machinery as "Run Mastodon
        Now", just with an extra one-off "regenerateCsvOnly" flag layered
        onto this run's settings only (never saved/persisted) -- see
        mastodon_tracker.py's main() for what that actually does:
        skips detection/linking entirely and just rewrites the CSV fresh
        from whatever's currently in each file's .mastodon project,
        honoring "Compute features after tracking"/"Interpolate missing
        spots" exactly like a normal pass would. If the longest-track crop
        is enabled, it re-runs automatically afterward against the
        refreshed CSV, same as after any other tracking pass."""
        self._run_mastodon_now(extra_settings={"regenerateCsvOnly": True},
                                action_label="Regenerating CSV for")

    def _on_force_retrack_toggled(self):
        """Confirms right when the box is TICKED (always on the GUI thread,
        unlike the moment a pass actually starts -- which can happen from
        the watch loop's background thread with no user present to ask) --
        this is destructive (discards the existing project/CSV, including
        any manual correction, for whatever gets tracked while it's on),
        so it's worth a clear heads-up before it's live rather than only
        after something's already been redone from scratch."""
        if not self.mastodon_force_retrack_var.get():
            return
        if not messagebox.askyesno(
                "Re-track timepoints already done?",
                "This discards the existing .mastodon project (and exported CSV) the next time "
                "each file is tracked while this stays ticked, and redoes detection+linking "
                "completely from scratch -- including throwing away any manual correction made "
                "in Mastodon's own GUI.\n\nContinue?"):
            self.mastodon_force_retrack_var.set(False)

    def _browse_fiji_exe(self):
        path = filedialog.askopenfilename(title="Select the Fiji/ImageJ executable")
        if path:
            self.fiji_exe_var.set(path)  # triggers the trace_add save callback

    def _save_mastodon_general_setting(self, *_args):
        """Covers the top of the Mastodon tab as one bundle under a single
        "Remember" checkbox -- enable, compute features, interpolate gaps,
        the Fiji executable path, the "Also write" flags, the timepoint
        limit, and the "Run Fiji in the background" (batch mode) checkbox.
        The Fiji executable used to have its own separate "Remember"
        checkbox; merged in here so there's only one for the whole section
        instead of two side by side, which was confusing. Does NOT
        include "Re-track timepoints already done" (deliberately never
        persisted -- see where that's defined)."""
        if self.mastodon_general_remember_var.get():
            self._app_settings["mastodon_general"] = {
                "enabled": self.mastodon_enabled_var.get(),
                "compute_features": self.mastodon_compute_features_var.get(),
                "interpolate_gaps": self.mastodon_interpolate_gaps_var.get(),
                "fiji_executable": self.fiji_exe_var.get().strip(),
                "write_csv": self.mastodon_write_csv_var.get(),
                "write_log": self.mastodon_write_log_var.get(),
                "keep_params_json": self.mastodon_keep_params_json_var.get(),
                "max_timepoints": self.mastodon_max_timepoints_var.get(),
                "batch_mode": self.fiji_hide_window_var.get(),
            }
        else:
            self._app_settings.pop("mastodon_general", None)
        # The old top-level key this used to live under, before the two
        # "Remember" checkboxes were merged into one -- cleared either way
        # so it can't linger and get read as a stale fallback (see
        # fiji_exe_var's initial value above) after the user has since
        # actively changed/unticked Remember here.
        self._app_settings.pop("fiji_executable", None)
        # Same idea: the hide-window checkbox used to save itself
        # unconditionally under its own top-level key, back when it was
        # disabled -- now folded into the bundle above like its siblings,
        # so this stale key is cleared the same way "fiji_executable" is.
        self._app_settings.pop("fiji_hide_window", None)
        _save_app_settings(self._app_settings)

    def _save_workers_setting(self, *_args):
        if self.workers_remember_var.get():
            self._app_settings["workers"] = self.workers_var.get()
        else:
            self._app_settings.pop("workers", None)
        _save_app_settings(self._app_settings)

    def _update_mastodon_detector_frame(self, *_args):
        """Shows whichever of self._mastodon_dog_frame /
        self._mastodon_stardist_frame matches the current detector-type
        combobox selection, and grid_remove()s the other one entirely.
        NOTE: this used to use tkraise() instead, on the theory that both
        frames sitting in the same grid cell (row=0, column=0 of the same
        container -- see where they're created) meant raising one on top
        was enough. That's only true when both frames are the same size;
        here they aren't (stardist_frame has 5 rows and a wider combobox
        vs. dog_frame's 4 narrower rows), so tkraise() only reordered
        which one painted OVER the shared region -- whichever frame was
        larger still stuck out and stayed visible/clickable around the
        edges of the smaller one on top, which is exactly the glitch seen
        with DoG selected but StarDist's "Model:" row and "Estimated
        diameter Z" row still bleeding through. grid_remove() actually
        takes the hidden frame out of the layout (its slot collapses to
        nothing), so only the active frame's own rows are ever painted or
        occupy space -- still no row renumbering needed elsewhere on this
        tab, since the container itself stays at row=11 either way."""
        if _MASTODON_DETECTOR_DISPLAY_TO_JSON.get(self.mastodon_detector_type_var.get()) == "stardist":
            self._mastodon_dog_frame.grid_remove()
            self._mastodon_stardist_frame.grid(row=0, column=0, sticky='w')
        else:
            self._mastodon_stardist_frame.grid_remove()
            self._mastodon_dog_frame.grid(row=0, column=0, sticky='w')

    def _on_mastodon_detector_type_changed(self, *_args):
        self._update_mastodon_detector_frame()
        self._save_mastodon_detector_setting()

    def _save_mastodon_detector_setting(self, *_args):
        if self.mastodon_detector_remember_var.get():
            self._app_settings["mastodon_detector"] = {
                "detectorTypeDisplay": self.mastodon_detector_type_var.get(),
                "diameterUm": self.mastodon_diameter_var.get(),
                "qualityThreshold": self.mastodon_quality_var.get(),
                "detect": self.mastodon_detect_var.get(),
                "behavior": self.mastodon_behavior_var.get(),
                "setupId": self.mastodon_channel_var.get(),
                "starDistModelDisplay": self.mastodon_stardist_model_var.get(),
                "starDistProbThreshold": self.mastodon_stardist_prob_var.get(),
                "starDistNmsThreshold": self.mastodon_stardist_nms_var.get(),
                "starDistEstimatedDiameterXY": self.mastodon_stardist_diam_xy_var.get(),
                "starDistEstimatedDiameterZ": self.mastodon_stardist_diam_z_var.get(),
            }
        else:
            self._app_settings.pop("mastodon_detector", None)
        _save_app_settings(self._app_settings)

    def _save_mastodon_linker_setting(self, *_args):
        if self.mastodon_linker_remember_var.get():
            self._app_settings["mastodon_linker"] = {
                "linkingMaxDistanceUm": self.mastodon_linking_dist_var.get(),
                "allowGapClosing": self.mastodon_gap_closing_var.get(),
                "gapClosingMaxDistanceUm": self.mastodon_gap_dist_var.get(),
                "maxFrameGap": self.mastodon_max_frame_gap_var.get(),
                "allowTrackSplitting": self.mastodon_splitting_var.get(),
                "splittingMaxDistanceUm": self.mastodon_splitting_dist_var.get(),
                "allowTrackMerging": self.mastodon_merging_var.get(),
                "mergingMaxDistanceUm": self.mastodon_merging_dist_var.get(),
            }
        else:
            self._app_settings.pop("mastodon_linker", None)
        _save_app_settings(self._app_settings)

    def _save_mastodon_crop_setting(self, *_args):
        try:
            max_tracks_to_save = int(self.mastodon_crop_max_tracks_var.get())
        except ValueError:
            max_tracks_to_save = 0
        if self.mastodon_crop_remember_var.get():
            self._app_settings["mastodon_crop"] = {
                "enabled": self.mastodon_crop_enabled_var.get(),
                "box_size_xy": self.mastodon_crop_size_xy_var.get(),
                "box_size_z": self.mastodon_crop_size_z_var.get(),
                "z_auto": self.mastodon_crop_z_auto_var.get(),
                "clamp": self.mastodon_crop_clamp_var.get(),
                "format": self.mastodon_crop_format_var.get(),
                "channels": self.mastodon_crop_channels_var.get(),
                "combine_channels": self.mastodon_crop_combine_var.get(),
                "mip": self.mastodon_crop_mip_var.get(),
                "mip_of_mip": self.mastodon_crop_mip_of_mip_var.get(),
                "tie_break_label": self.mastodon_crop_tie_break_var.get(),
                "max_tracks": max_tracks_to_save,
                "split_timepoints": self.mastodon_crop_split_var.get(),
            }
        else:
            self._app_settings.pop("mastodon_crop", None)
        _save_app_settings(self._app_settings)

    def _gather_mastodon_options(self, force=False):
        """Mirrors _gather_options()'s style: returns (settings_dict, error).
        Reads every Tkinter variable this whole feature needs in one place,
        so callers can call this ONCE on the GUI thread and hand the plain
        dict on to worker threads -- see _track_with_mastodon for why that
        matters. Skips validating the numeric fields entirely when tracking
        is disabled, same as before, so an unrelated blank/invalid field
        doesn't block anything for someone who isn't using this feature.
        force=True bypasses the "enabled" checkbox check entirely -- for
        "Run Mastodon Now", which is an explicit one-off request and
        shouldn't require also opting into auto-tracking after every future
        conversion."""
        if not force and not self.mastodon_enabled_var.get():
            return dict(enabled=False), None
        behavior_map = {"Add": "ADD", "Replace": "REPLACE",
                        "Don't add": "DONTADD", "Remove all": "REMOVEALL"}
        # "dog" unless the combobox is explicitly on "StarDist" -- an
        # unrecognized display string (shouldn't happen from a readonly
        # combobox, but a stale/hand-edited app_settings.json could produce
        # one) falls back to "dog" here too, same as mastodon_tracker.py's
        # own detectorType fallback.
        detector_type_json = _MASTODON_DETECTOR_DISPLAY_TO_JSON.get(
            self.mastodon_detector_type_var.get(), "dog")
        try:
            diameter = float(self.mastodon_diameter_var.get())
            quality = float(self.mastodon_quality_var.get())
            linking_dist = float(self.mastodon_linking_dist_var.get())
            gap_dist = float(self.mastodon_gap_dist_var.get())
            max_frame_gap = int(self.mastodon_max_frame_gap_var.get())
            splitting_dist = float(self.mastodon_splitting_dist_var.get())
            merging_dist = float(self.mastodon_merging_dist_var.get())
            channel = int(self.mastodon_channel_var.get())
            # Only meaningful when detector_type_json == "stardist", but
            # parsed either way (same as diameter/quality above are parsed
            # even when "dog" is selected) -- one shared validation path,
            # and the fields always hold valid default text unless someone
            # broke them by hand.
            star_dist_prob_threshold = float(self.mastodon_stardist_prob_var.get())
            star_dist_nms_threshold = float(self.mastodon_stardist_nms_var.get())
            star_dist_diam_xy = float(self.mastodon_stardist_diam_xy_var.get())
            star_dist_diam_z_raw = self.mastodon_stardist_diam_z_var.get().strip()
            star_dist_diam_z = float(star_dist_diam_z_raw) if star_dist_diam_z_raw else -1.0
        except ValueError:
            return None, "Mastodon Tracking tab: all distance/threshold/gap fields must be numbers."
        if channel < 0:
            return None, "Mastodon Tracking tab: \"Channel to track\" must be 0 or a positive whole number."
        if self.mastodon_interpolate_gaps_var.get() and not self.mastodon_write_csv_var.get():
            return None, ("Mastodon Tracking tab: \"Interpolate missing spots\" needs \"CSV export\" "
                          "turned on above -- there's nothing for it to write into otherwise.")
        max_timepoints_raw = self.mastodon_max_timepoints_var.get().strip()
        max_timepoints = None
        if max_timepoints_raw:
            try:
                max_timepoints = int(max_timepoints_raw)
                if max_timepoints <= 0:
                    raise ValueError
            except ValueError:
                return None, "Mastodon Tracking tab: \"Stop tracking after\" must be blank or a positive whole number."
        crop_box_size_xy = None
        crop_box_size_z = None
        crop_clamp = self.mastodon_crop_clamp_var.get()
        crop_max_tracks = 0
        if self.mastodon_crop_enabled_var.get():
            if not self.mastodon_write_csv_var.get():
                return None, ("Mastodon Tracking tab: the longest-track crop needs \"CSV export\" "
                              "turned on above (that's where the tracked coordinates come from).")
            try:
                crop_box_size_xy = int(self.mastodon_crop_size_xy_var.get())
                if crop_box_size_xy < 2:
                    raise ValueError
            except ValueError:
                return None, "Mastodon Tracking tab: crop \"Box size XY\" must be a whole number of 2 or more."
            if self.mastodon_crop_z_auto_var.get():
                crop_box_size_z = "auto"
            else:
                try:
                    crop_box_size_z = int(self.mastodon_crop_size_z_var.get())
                    if crop_box_size_z < 2:
                        raise ValueError
                except ValueError:
                    return None, "Mastodon Tracking tab: crop \"Z\" (box size) must be a whole number of 2 or more."
            try:
                crop_max_tracks = int(self.mastodon_crop_max_tracks_var.get())
                if crop_max_tracks < 0:
                    raise ValueError
            except ValueError:
                return None, "Mastodon Tracking tab: crop \"Max tracks\" must be 0 or a positive whole number."
        try:
            # Reuses the same "Parallel worker processes" field as the main
            # conversion (Advanced tab) -- one less setting to duplicate,
            # and it's already the number the user has decided their
            # machine can handle.
            crop_workers = max(1, int(self.workers_var.get()))
        except ValueError:
            crop_workers = 1
        return dict(
            enabled=True,
            # Consumed locally in _track_with_mastodon/_launch_mastodon_process,
            # not sent to Fiji.
            fiji_executable=self.fiji_exe_var.get().strip(),
            keep_params_json=self.mastodon_keep_params_json_var.get(),
            max_timepoints=max_timepoints,
            # Consumed locally too, in _extract_track_crop (pure Python, no
            # Fiji needed) -- not written to the JSON params file either.
            crop_box_size_xy=crop_box_size_xy,
            crop_box_size_z=crop_box_size_z,
            crop_clamp=crop_clamp,
            crop_format="ome-zarr" if self.mastodon_crop_format_var.get() == "OME-Zarr" else "tiff",
            crop_workers=crop_workers,
            crop_channels=self.mastodon_crop_channels_var.get().strip() or None,
            crop_combine_channels=self.mastodon_crop_combine_var.get(),
            crop_mip=self.mastodon_crop_mip_var.get(),
            crop_mip_of_mip=self.mastodon_crop_mip_of_mip_var.get(),
            crop_tie_break="all" if self.mastodon_crop_tie_break_var.get() == "Crop all" else "first",
            crop_max_tracks=crop_max_tracks,
            crop_split_timepoints=self.mastodon_crop_split_var.get(),
            # Everything below is written into <stem>_tracking_params.json
            # and read back by mastodon_tracker.py -- keys here
            # must match what that script's JSON loading block expects.
            detectorType=detector_type_json,
            diameterUm=diameter,
            qualityThreshold=quality,
            setupId=channel,
            detectType="brighter" if self.mastodon_detect_var.get() == "bright blobs" else "darker",
            addBehavior=behavior_map[self.mastodon_behavior_var.get()],
            starDistModelType=_STARDIST_MODEL_DISPLAY_TO_ENUM.get(
                self.mastodon_stardist_model_var.get(), "DEMO"),
            starDistProbThreshold=star_dist_prob_threshold,
            starDistNmsThreshold=star_dist_nms_threshold,
            starDistEstimatedDiameterXY=star_dist_diam_xy,
            starDistEstimatedDiameterZ=star_dist_diam_z,
            linkingMaxDistanceUm=linking_dist,
            allowGapClosing=self.mastodon_gap_closing_var.get(),
            gapClosingMaxDistanceUm=gap_dist,
            maxFrameGap=max_frame_gap,
            allowTrackSplitting=self.mastodon_splitting_var.get(),
            splittingMaxDistanceUm=splitting_dist,
            allowTrackMerging=self.mastodon_merging_var.get(),
            mergingMaxDistanceUm=merging_dist,
            writeCsv=self.mastodon_write_csv_var.get(),
            writeLog=self.mastodon_write_log_var.get(),
            # A hard override of the checkbox above, on purpose: TrackID/X/Y/Z
            # (all the longest-track crop and "Interpolate missing spots" ever
            # need) come straight from the spot/graph objects, not the feature
            # system -- CSV export works fine without computing features at
            # all, it just leaves the EXTRA feature columns (intensity,
            # ellipsoid, etc.) blank. So this must never silently turn back on
            # just because CSV export is ticked -- unticking it here has to
            # mean "never compute features," full stop, matching what the
            # checkbox's own label says.
            computeFeaturesEachUpdate=self.mastodon_compute_features_var.get(),
            interpolateMissingSpots=self.mastodon_interpolate_gaps_var.get(),
            forceRetrack=self.mastodon_force_retrack_var.get(),
            batchMode=self.fiji_hide_window_var.get(),
        ), None

    @staticmethod
    def _mastodon_state_path(xml_path):
        """Same naming mastodon_tracker.py derives by default
        (<stem>.mastodon.track_state.json next to the XML) -- used here to
        peek at how many timepoints have been tracked so far *without*
        having to launch Fiji just to find out."""
        return xml_path.with_name(xml_path.stem + ".mastodon.track_state.json")

    def _mastodon_timepoints_tracked_so_far(self, xml_path):
        state_path = self._mastodon_state_path(xml_path)
        if not state_path.is_file():
            return 0
        try:
            with open(state_path, "r") as f:
                state = json.load(f)
            return state.get("lastTrackedTimepoint", -1) + 1
        except Exception:
            return 0

    @staticmethod
    def _xml_declared_setup_ids(xml_path):
        """Every ViewSetup id declared in the dataset XML -- the valid range
        for "Channel to track" (setupId). Plain ElementTree parse, mirrors
        read_declared_setup_ids in mastodon_tracker.py, so a stale/
        wrong channel can be caught here WITHOUT launching Fiji. Returns
        None if the XML can't be read/parsed yet (mid-write) -- same "can't
        tell, don't block" convention as the script's own version."""
        try:
            tree = ET.parse(str(xml_path))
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

    def _xml_complete_timepoints(self, xml_path):
        """(total_declared, set_of_complete_timepoints) for the dataset XML --
        range(<Timepoints><last>+1) minus <MissingViews>, mirroring
        read_timepoint_completeness in mastodon_tracker.py. Returns
        (None, None) if the XML can't be parsed yet."""
        try:
            tree = ET.parse(str(xml_path))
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
        missing = set()
        missing_el = seq.find("MissingViews")
        if missing_el is not None:
            for mv in missing_el.findall("MissingView"):
                t = mv.get("timepoint")
                if t is not None:
                    try:
                        missing.add(int(t))
                    except ValueError:
                        pass
        complete = set(t for t in range(total_declared) if t not in missing)
        return total_declared, complete

    def _mastodon_pre_launch_reason_to_skip(self, xml_path, mastodon_settings):
        """Returns a short reason-string if a Fiji tracking pass for xml_path
        would have nothing to do (or would immediately error out on a wrong
        "Channel to track"), or None if a pass genuinely should be launched.
        Lets the watch loop skip launching Fiji entirely for the common
        "nothing new"/"wrong channel" cases -- the exact checks
        mastodon_tracker.py's main() does, but done here in plain
        Python before paying the cost of (and risking a hang from) a full
        Fiji/JVM launch. Deliberately conservative: anything it can't
        determine (XML not parseable yet, force-retrack/regenerate modes)
        returns None so the pass still launches and the script itself
        decides, exactly as before."""
        # Never pre-empt the deliberate one-off modes -- let the script run.
        if mastodon_settings.get("forceRetrack") or mastodon_settings.get("regenerateCsvOnly"):
            return None
        setup_ids = self._xml_declared_setup_ids(xml_path)
        setup_id = mastodon_settings.get("setupId", 0)
        if setup_ids is not None and setup_id not in setup_ids:
            return ("\"Channel to track\" is set to %s, but %s only declares setup(s) %s "
                    "-- not launching Fiji. Fix \"Channel to track\" on the Mastodon tab "
                    "(0 is the first/only channel for a single-channel dataset)."
                    % (setup_id, xml_path.name, sorted(setup_ids)))
        total_declared, complete = self._xml_complete_timepoints(xml_path)
        if total_declared is None:
            return None  # can't read yet -- let the script decide, as before
        last_tracked = self._mastodon_timepoints_tracked_so_far(xml_path) - 1
        if not any(t > last_tracked for t in complete):
            return ("nothing new to track (%d of %d declared timepoint(s) complete; "
                    "already tracked through timepoint %d) -- not launching Fiji."
                    % (len(complete), total_declared, last_tracked))
        return None


    def _launch_mastodon_process(self, cmd, hide_window):
        """Starts the Fiji command, on a hidden desktop if requested and
        available, falling back to a normal (visible) launch otherwise.
        Returns (proc, used_hidden_desktop, private_tmp_dir). proc is
        either a real subprocess.Popen or a _HiddenDesktopProcess -- both
        expose the same .stdout/.wait()/.poll()/.kill()/.returncode
        surface. private_tmp_dir is created fresh for this one launch and
        must be removed by the caller once proc has fully exited.

        Every launch gets its own private TEMP/TMP rather than inheriting
        ours. This matters a lot more than it looks: ImageJ2's legacy
        layer (net.imagej.legacy.SingleInstance) uses a small stub file
        under the temp directory plus an RMI connection to detect "is
        another ImageJ already running as this user" -- meant so double-
        clicking Fiji twice doesn't open two windows. It was never
        designed for us launching several independent headless tracking
        passes at once: when two launches share the same temp directory,
        the second one can find the first via that stub file and hand its
        `--run ... paramsJsonPath=...` arguments off to it via RMI instead
        of starting its own JVM -- which explains a cluster of symptoms
        seen in practice: repeated "Could not connect to existing ImageJ
        instance" / RMI ConnectException / EOFException / NullPointerException
        messages, occasional detector crashes that only make sense if two
        passes' state collided inside one shared JVM, and -- confirmed
        directly -- a "File not found: ..._tracking_params.json" MODAL
        DIALOG: a hand-off arrives at the shared instance for a params
        file our own code already deleted, because the launch we were
        actually watching had already exited (having only handed off, not
        done the real work) and we assumed that pass was done. That modal
        dialog, sitting on a hidden or otherwise-unwatched window with
        nothing to dismiss it, is a very plausible explanation for
        Fiji processes that stay in Task Manager indefinitely until killed
        by hand. Giving each launch its own temp directory means the stub
        file is never in the same place twice, so this whole mechanism
        never triggers -- each launch becomes a genuinely independent JVM,
        which is what this was always supposed to be doing."""
        private_tmp_dir = tempfile.mkdtemp(prefix="fiji_mastodon_")
        env = os.environ.copy()
        env["TEMP"] = private_tmp_dir
        env["TMP"] = private_tmp_dir
        if hide_window and os.name == "nt":
            try:
                return _HiddenDesktopProcess(cmd, env=env), True, private_tmp_dir
            except ImportError:
                self._log("\"Run Fiji in the background\" is ticked but the pywin32 package "
                          "isn't installed -- falling back to a normal, visible run this time. "
                          "Install it with: pip install pywin32")
            except Exception:
                self._log("Could not start Fiji on a hidden desktop, falling back to a normal, "
                          "visible run this time:\n" + traceback.format_exc())
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 universal_newlines=True, bufsize=1,
                                 env=env,
                                 # New session (POSIX only -- no-op on Windows) so this
                                 # process gets its own process group, separate from ours.
                                 # _kill_process_tree relies on that: without it, killpg
                                 # on this PID's group could reach back into our own
                                 # process instead of staying scoped to just Fiji.
                                 start_new_session=(os.name != "nt"))
        return proc, False, private_tmp_dir

    @staticmethod
    def _kill_process_tree(proc):
        """Kills proc AND every descendant process it spawned -- not just
        proc's own PID. Needed because Fiji's native launcher
        (ImageJ-win64.exe on Windows, or the shell-script launcher on
        Linux/Mac) spawns a separate child java(w) process and just waits
        on it; a plain proc.kill() (TerminateProcess on Windows, SIGKILL on
        POSIX) only ever touches the exact PID it's given. Killing just the
        launcher while its child JVM keeps running is exactly how a Fiji
        process ends up orphaned in the background indefinitely -- it's no
        longer attached to anything this app is tracking, so nothing here
        would ever clean it up again."""
        pid = getattr(proc, "pid", None)
        if pid is None:
            try:
                proc.kill()
            except Exception:
                pass
            return
        killed_tree = False
        if os.name == "nt":
            try:
                # /T = also kill child processes; /F = force. Works the same
                # whether proc is a plain subprocess.Popen or a
                # _HiddenDesktopProcess -- taskkill only needs the PID, it
                # doesn't care how the process was originally launched.
                subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"],
                                capture_output=True, timeout=15)
                killed_tree = True
            except Exception:
                killed_tree = False
        else:
            try:
                os.killpg(os.getpgid(pid), signal.SIGKILL)
                killed_tree = True
            except Exception:
                killed_tree = False
        if not killed_tree:
            # Last resort -- at least kill the top-level process even if we
            # couldn't reach its children (e.g. taskkill missing from PATH,
            # or the process already exited on its own between the checks
            # above and here).
            try:
                proc.kill()
            except Exception:
                pass

    def _start_crop_progress_task(self):
        """Registers a new entry in self._crop_progress_tasks (a [done,
        total] pair, both starting at 0) and returns its id -- called once
        per core.extract_longest_track_crops invocation, before it starts,
        so _update_crop_progress_ui has something to sum across even
        before the first progress_callback(0, total) call reports the
        real total."""
        task_id = object()
        with self._crop_progress_lock:
            self._crop_progress_tasks[task_id] = [0, 0]
        return task_id

    def _crop_progress_callback_for(self, task_id):
        """Returns a progress_callback(done, total) closure bound to
        task_id for core.extract_longest_track_crops to call -- may be
        called from worker threads, not just the caller's own thread (see
        that function's docstring), so this only ever touches Tk via
        self.after(0, ...), never directly."""
        def _cb(done, total):
            with self._crop_progress_lock:
                if task_id in self._crop_progress_tasks:
                    self._crop_progress_tasks[task_id] = [done, total]
            self.after(0, self._update_crop_progress_ui)
        return _cb

    def _finish_crop_progress_task(self, task_id):
        """Removes task_id once its crop is done (success, error, or
        skipped) -- called from a `finally`, so it always runs."""
        with self._crop_progress_lock:
            self._crop_progress_tasks.pop(task_id, None)
        self.after(0, self._update_crop_progress_ui)

    def _update_crop_progress_ui(self):
        """Runs on the Tk main thread only. Sums done/total across every
        currently-registered crop task (usually one, but a parallel "Run
        Mastodon Now (all)" batch -- or a watch session overlapping a
        manual run -- can have more than one crop running at once, in
        which case this shows their COMBINED progress on the one shared
        bar) and updates the progress bar + label -- or hides both
        entirely once nothing is running, so the tab doesn't permanently
        carry a bar that's just sitting there empty."""
        with self._crop_progress_lock:
            tasks = list(self._crop_progress_tasks.values())
        n_active = len(tasks)
        total = sum(t for _d, t in tasks)
        done = sum(d for d, _t in tasks)
        if n_active == 0 or total <= 0:
            self.crop_progress_bar.pack_forget()
            self.crop_progress_label_var.set("")
            return
        self.crop_progress_bar['maximum'] = total
        self.crop_progress_bar['value'] = min(done, total)
        if not self.crop_progress_bar.winfo_ismapped():
            self.crop_progress_bar.pack(side='left', fill='x', expand=True, padx=(8, 0))
        active_note = f" ({n_active} crop(s) running)" if n_active > 1 else ""
        self.crop_progress_label_var.set(f"Longest-track crop: {done}/{total} timepoint read(s)"
                                          f"{active_note}")

    def _convert_progress_hook(self, thread_ident, done, total):
        """Passed to TextRedirector as progress_hook -- called (from
        whichever background thread is converting) every time a "[done/
        total] wrote/FAILED setup..." line is printed by core.convert().
        Updates this thread's entry and schedules a UI refresh; may be
        called from several different threads concurrently (one per
        file, when converting more than one in parallel), each only ever
        touching its OWN dict entry."""
        with self._convert_progress_lock:
            self._convert_progress_tasks[thread_ident] = [done, total]
        self.after(0, self._update_convert_progress_ui)

    def _finish_convert_progress_thread(self, thread_ident=None):
        """Clears one thread's progress entry once its current file is
        done converting (success or error) -- called from a `finally`,
        so it always runs, and so a thread pool reusing that thread for
        an unrelated later file doesn't inherit a stale 100%-done entry
        in between. Defaults to the calling thread's own ident."""
        tid = thread_ident if thread_ident is not None else threading.get_ident()
        with self._convert_progress_lock:
            self._convert_progress_tasks.pop(tid, None)
        self.after(0, self._update_convert_progress_ui)

    def _update_convert_progress_ui(self):
        """Runs on the Tk main thread only. Same idea as
        _update_crop_progress_ui -- sums done/total across every
        currently-converting file (one thread each) onto one shared bar,
        and hides it entirely once nothing is converting."""
        with self._convert_progress_lock:
            tasks = list(self._convert_progress_tasks.values())
        n_active = len(tasks)
        total = sum(t for _d, t in tasks)
        done = sum(d for d, _t in tasks)
        if n_active == 0 or total <= 0:
            self.convert_progress_bar.pack_forget()
            self.convert_progress_label_var.set("")
            return
        self.convert_progress_bar['maximum'] = total
        self.convert_progress_bar['value'] = min(done, total)
        if not self.convert_progress_bar.winfo_ismapped():
            self.convert_progress_bar.pack(side='left', fill='x', expand=True, padx=(8, 8))
        active_note = f" ({n_active} file(s) converting)" if n_active > 1 else ""
        self.convert_progress_label_var.set(f"Conversion: {done}/{total} view(s){active_note}")


    def _extract_track_crop(self, xml_path, box_size_xy, box_size_z, crop_format, crop_channels,
                             workers, clamp=False, combine_channels=False, mip=False,
                             mip_of_mip=False, tie_break="first", max_tracks=0,
                             split_timepoints=False):
        """Runs core.extract_longest_track_crops (pure Python/zarr, no Fiji
        needed) right after a tracking pass that had both the crop feature
        and CSV export turned on -- one output file per selected channel
        (or every channel, if crop_channels is blank/None), all sharing
        the same track/timepoints -- unless combine_channels is set, in
        which case all selected channels land in a single output file
        instead (per timepoint too, if split_timepoints is set). Called on
        whatever thread _track_with_mastodon is running on -- cheap enough
        (a handful of small region reads per channel) not to need its own
        executor. Re-picks the longest track (subject to tie_break, capped
        at max_tracks when tie_break="all") and overwrites the crop
        output(s) fresh every time, since which track is longest can
        change as more gets tracked."""
        csv_path = xml_path.with_name(xml_path.stem + "_tracked.csv")
        # A brief retry rather than a single check: the CSV is written and
        # closed by the Fiji subprocess just before it exits, and on a
        # network drive there can be a short lag before another process
        # (this one) sees the file -- without this, that lag alone would
        # make the crop step silently do nothing, indistinguishable from
        # it never having been triggered at all.
        for attempt in range(5):
            if csv_path.is_file():
                break
            time.sleep(0.5)
        else:
            self._log(f"Longest-track crop: skipped for {xml_path.name} -- no {csv_path.name} "
                      f"found (waited {5 * 0.5:.0f}s). \"CSV export\" should be on -- the crop "
                      f"checkbox normally forces it on automatically, so this would mean "
                      f"something unusual happened to that file specifically.")
            return
        zarr_path = xml_path.with_name(xml_path.stem + ".ome.zarr")
        # All crop output (the volume(s), split-timepoint subfolders, and
        # MIPs alike) lands under a "Results" subfolder next to the
        # .mastodon project, instead of directly alongside it -- keeps a
        # busy tracking folder (project, CSV, log, params JSON) visually
        # separated from what's meant to be handed off/opened elsewhere.
        results_dir = xml_path.parent / "Results"
        self._log(f"=== Longest-track crop: starting for {xml_path.name} ===")
        start_time = time.monotonic()
        task_id = self._start_crop_progress_task()
        try:
            results = core.extract_longest_track_crops(
                csv_path, zarr_path, xml_path, box_size_xy, box_size_z, crop_format,
                results_dir, xml_path.stem, channel_spec=crop_channels, workers=workers,
                clamp=clamp, tie_break=tie_break, max_tracks=max_tracks,
                combine_channels=combine_channels, mip=mip, mip_of_mip=mip_of_mip,
                split_timepoints=split_timepoints,
                progress_callback=self._crop_progress_callback_for(task_id))
        except Exception:
            self._log(f"=== Longest-track crop: FAILED for {xml_path.name} "
                      f"({time.monotonic() - start_time:.1f}s) ===\n" + traceback.format_exc())
            return
        finally:
            self._finish_crop_progress_task(task_id)
        n_ok = n_err = 0
        for r in results:
            chan_desc = ("all selected channels" if len(r['setup_ids']) > 1
                        else f"channel {r['setup_ids'][0]}")
            kind_desc = {"mip": "MIP", "mip_of_mip": "MIP-of-MIP"}.get(r.get('kind'), "volume")
            if "error" in r:
                n_err += 1
                self._log(f"Longest-track crop: track {r['track_id']}, {chan_desc}, {kind_desc} "
                          f"skipped for {xml_path.name} -- {r['error']}")
            else:
                n_ok += 1
                n_files = r.get('n_files', 1)
                if n_files > 1:
                    self._log(f"Longest-track crop: track {r['track_id']}, {chan_desc}, {kind_desc} "
                              f"({r['n_frames']} timepoint(s), {n_files} file(s)) written to "
                              f"{r['output_path'].name}/.")
                else:
                    self._log(f"Longest-track crop: track {r['track_id']}, {chan_desc}, {kind_desc} "
                              f"({r['n_frames']} timepoint(s)) written to {r['output_path'].name}.")
        elapsed = time.monotonic() - start_time
        self._log(f"=== Longest-track crop: finished for {xml_path.name} "
                  f"({n_ok} output(s) written, {n_err} skipped, {elapsed:.1f}s) ===")

    def _cleanup_bdv_settings_xml(self, xml_path):
        """Deletes the "<xml-stem>.settings.xml" file BigDataViewer writes
        as a side effect of Mastodon opening the dataset (brightness/
        contrast, bookmarks -- see the comment near the top of
        mastodon_tracker.py's main()) -- there's no interactive
        viewer session for it to be useful to here, so it's just clutter.

        Called only from _track_with_mastodon, AFTER the Fiji subprocess
        has been confirmed to have exited (proc.wait() already returned)
        -- deliberately not from inside the script itself: if BDV writes
        this via a JVM shutdown hook (a common Swing/AWT "persist state on
        exit" pattern), it wouldn't exist yet at any earlier point in the
        script, so a delete attempted there would just miss it every time.
        This is the earliest point the file is guaranteed to already exist
        if it's going to, and the only point this process can no longer
        hold a lock on it.

        Retries a few times with a short delay -- even after the JVM
        itself has exited, a moment's delay before Windows actually
        releases a handle (antivirus/indexing briefly scanning a freshly-
        written file) isn't unusual. If it still can't be removed after
        that, logs it clearly instead of failing silently -- most likely
        cause at that point is a lingering Fiji process that hasn't fully
        exited yet, a known quirk of Fiji's native launcher (see
        github.com/imagej/imagej-launcher#47) independent of anything this
        tool does."""
        settings_path = xml_path.with_name(xml_path.stem + ".settings.xml")
        if not settings_path.is_file():
            return
        for attempt in range(5):
            try:
                settings_path.unlink()
                return
            except OSError:
                if attempt < 4:
                    time.sleep(0.5)
        self._log(f"Note: couldn't remove {settings_path.name} (BigDataViewer's leftover "
                  f"brightness/contrast/bookmarks file -- unused by anything here) -- still "
                  f"locked by something, most likely a lingering Fiji process that hasn't "
                  f"fully exited yet (a known Fiji launcher quirk: "
                  f"github.com/imagej/imagej-launcher#47, independent of this tool). Safe to "
                  f"delete by hand once whatever's holding it clears -- if it doesn't on its "
                  f"own, signing out and back in releases it.")

    def _track_with_mastodon(self, xml_path, mastodon_settings):
        """Runs one incremental Mastodon tracking pass on xml_path, blocking
        the calling (worker/executor) thread until Fiji exits -- never call
        this from the Tk main thread. Safe/cheap to call even when nothing
        new is there yet: the Fiji script itself figures out whether any
        untracked, fully-written timepoints exist and simply logs and exits
        right away if not.

        mastodon_settings is the dict from _gather_mastodon_options(),
        gathered ONCE on the GUI thread (at "Start watching"/"Convert"
        time) and handed down through the executors -- deliberately NOT
        re-read here via self.<var>.get(). Tkinter variables aren't safe to
        read from a non-GUI thread: while the watch loop is actively
        scanning and logging (both driving GUI updates from background
        threads via self.after/the log queue), a .get() call made directly
        from this executor thread could contend with that GUI activity and
        stall for a long time -- which looked exactly like "tracking only
        actually starts once I stop watching", since stopping quiets down
        all that GUI activity and lets a stuck .get() finally go through.
        Passing a plain dict down avoids touching Tk from this thread at
        all."""
        if not mastodon_settings.get("enabled"):
            return
        settings = dict(mastodon_settings)  # copy -- this dict is shared
                                             # across every call for the
                                             # whole watch session, so the
                                             # .pop()s below must not mutate
                                             # the caller's copy
        settings.pop("enabled", None)
        fiji_exe = settings.pop("fiji_executable")
        keep_params_json = settings.pop("keep_params_json")
        max_timepoints = settings.pop("max_timepoints")
        crop_box_size_xy = settings.pop("crop_box_size_xy")
        crop_box_size_z = settings.pop("crop_box_size_z")
        crop_clamp = settings.pop("crop_clamp")
        crop_format = settings.pop("crop_format")
        crop_workers = settings.pop("crop_workers")
        crop_channels = settings.pop("crop_channels")
        crop_combine_channels = settings.pop("crop_combine_channels")
        crop_mip = settings.pop("crop_mip")
        crop_mip_of_mip = settings.pop("crop_mip_of_mip")
        crop_tie_break = settings.pop("crop_tie_break")
        crop_max_tracks = settings.pop("crop_max_tracks")
        crop_split_timepoints = settings.pop("crop_split_timepoints")
        if max_timepoints is not None:
            tracked_so_far = self._mastodon_timepoints_tracked_so_far(xml_path)
            if tracked_so_far >= max_timepoints:
                key = str(xml_path)
                if key not in self._mastodon_max_reached_notified:
                    self._mastodon_max_reached_notified.add(key)
                    self._log(f"Mastodon: {xml_path.name} has reached the configured limit of "
                              f"{max_timepoints} tracked timepoint(s) -- no further tracking "
                              f"passes for it (conversion continues normally).")
                return
        if not fiji_exe or not os.path.isfile(fiji_exe):
            self._log(f"Mastodon tracking skipped for {xml_path.name}: Fiji executable not set "
                      f"or not found (see the \"6. Mastodon Tracking\" tab).")
            return
        if not MASTODON_TRACK_SCRIPT.is_file():
            self._log(f"Mastodon tracking skipped: {MASTODON_TRACK_SCRIPT.name} not found next "
                      f"to this GUI script.")
            return
        write_log = settings["writeLog"]

        params = {"xmlPath": str(xml_path)}
        params.update(settings)

        # All settings travel via a small JSON file rather than as several
        # "key=value" tokens on the command line -- on at least one real
        # Windows + Fiji setup, passing more than one script parameter that
        # way reliably broke with "[WARNING] Unmatched input: <name>" for
        # every parameter after the first, regardless of quoting. A single
        # file-path argument (no commas, nothing to mis-parse) sidesteps
        # that entirely. Deleted again afterwards unless "Keep the params
        # JSON" is ticked -- it's just a one-shot handoff file.
        params_json_path = xml_path.with_name(xml_path.stem + "_tracking_params.json")
        try:
            with open(params_json_path, "w") as f:
                json.dump(params, f, indent=2)
        except Exception:
            self._log(f"ERROR writing {params_json_path.name}:\n" + traceback.format_exc())
            return

        arg_string = "paramsJsonPath=" + _format_mastodon_param(str(params_json_path))
        # NOTE: deliberately NOT passing --headless. Mastodon's own
        # scripting gateway (Mamut.newProject / Mamut.open) unconditionally
        # constructs a WindowManager -> PreferencesDialog (a Swing JDialog)
        # as part of opening a project -- merely *constructing* an AWT
        # Frame/Dialog requires a non-headless JVM, even though nothing
        # ever calls .setVisible() on it. With --headless this fails with
        # java.awt.HeadlessException before any tracking happens at all.
        # Since this always runs on your own logged-in desktop session (not
        # a true headless server), dropping --headless is safe -- a real
        # display exists (or, with "Run Fiji in the background" on, a
        # hidden one -- see _HiddenDesktopProcess), so the dialog can be
        # constructed without ever being shown, and the script still exits
        # on its own afterwards via the explicit System.exit(0) at the end
        # of mastodon_tracker.py, so it won't linger or block
        # anything.
        cmd = [fiji_exe, "--ij2", "--console",
               "--run", str(MASTODON_TRACK_SCRIPT), arg_string]

        # The Jython script writes its own log file next to the XML
        # (<stem>_tracking.log, if "Log file" is ticked) independently of
        # anything we capture from its stdout -- so we read that afterwards
        # as the source of truth, regardless of whether the console capture
        # below worked (it won't, running on a hidden desktop) or the
        # subprocess call below timed out.
        resolved_log = xml_path.with_name(xml_path.stem + "_tracking.log")
        log_size_before = resolved_log.stat().st_size if resolved_log.is_file() else 0
        # Also watched for activity below, alongside the log -- this one
        # always exists once a project's been opened/saved regardless of
        # the "Log file" setting, so it's a signal source even when logging
        # is off.
        resolved_mastodon = xml_path.with_suffix(".mastodon")
        mastodon_mtime_before = (resolved_mastodon.stat().st_mtime
                                  if resolved_mastodon.is_file() else None)

        self._log(f"=== Mastodon: checking {xml_path.name} for new timepoints to track ===")
        self._log("[mastodon] command: " + subprocess.list2cmdline(cmd))
        proc = None
        private_tmp_dir = None
        try:
            # hide_window=False unconditionally: the old hidden-Windows-
            # desktop mechanism this enables is retired from GUI control
            # (see "Run Fiji in the background" on the Mastodon tab, which
            # now uses batchMode -- an ImageJ-internal flag sent through
            # the JSON params -- instead). _launch_mastodon_process /
            # _HiddenDesktopProcess are left in place rather than deleted,
            # in case the hidden-desktop approach is worth revisiting.
            proc, hidden, private_tmp_dir = self._launch_mastodon_process(cmd, hide_window=False)
            if hidden:
                self._log("[mastodon] running on a hidden desktop -- no console output below; "
                          f"tick \"Log file\" on the Mastodon Tracking tab for visibility into "
                          f"what a pass actually did.")
            with self._mastodon_proc_lock:
                self._mastodon_procs.add(proc)
            self.after(0, self._update_mastodon_stop_button)

            # last_activity is a 1-element list (not a plain float) so
            # _pump_stdout can update it from its own thread with a simple
            # assignment -- CPython list-item assignment is atomic, so no
            # extra lock is needed just for this.
            last_activity = [time.monotonic()]
            # Set True the moment mastodon_tracker.py's own final
            # success line is seen -- "Tracked timepoints ..." or "Nothing
            # new to track ..." (see its main()), both printed only once
            # the script has fully finished its real work (CSV/log/project
            # already written) and is on its way to exiting. Triggers the
            # longest-track crop immediately (see _maybe_trigger_crop below)
            # rather than waiting for the process to actually exit -- the
            # crop only needs the CSV, which is already flushed and closed
            # by this point, so there's nothing to gain from waiting out
            # whatever the launcher does afterward (including, possibly,
            # the known hang this whole timeout dance exists for).
            script_completed = [False]
            script_completed_at = [None]
            crop_triggered = [False]
            crop_trigger_lock = threading.Lock()

            def _maybe_trigger_crop():
                if not crop_box_size_xy or not crop_box_size_z or not settings.get("writeCsv"):
                    return
                with crop_trigger_lock:
                    if crop_triggered[0]:
                        return
                    crop_triggered[0] = True
                key = str(xml_path)
                with self._crop_inflight_lock:
                    if key in self._crop_inflight:
                        self._log(f"Longest-track crop: {xml_path.name} already has a crop "
                                  f"extraction running -- not starting another one yet.")
                        return
                    self._crop_inflight.add(key)

                def _run_crop():
                    try:
                        self._extract_track_crop(xml_path, crop_box_size_xy, crop_box_size_z,
                                                  crop_format, crop_channels, crop_workers,
                                                  crop_clamp, combine_channels=crop_combine_channels,
                                                  mip=crop_mip, mip_of_mip=crop_mip_of_mip,
                                                  tie_break=crop_tie_break,
                                                  max_tracks=crop_max_tracks,
                                                  split_timepoints=crop_split_timepoints)
                    finally:
                        with self._crop_inflight_lock:
                            self._crop_inflight.discard(key)

                threading.Thread(target=_run_crop, daemon=True).start()

            def _note_if_completed(line):
                if ("Tracked timepoints" in line or "Nothing new to track" in line
                        or "CSV regenerated" in line or "ERROR:" in line):
                    if not script_completed[0]:
                        script_completed[0] = True
                        script_completed_at[0] = time.monotonic()
                    _maybe_trigger_crop()

            reader = None
            if proc.stdout is not None:
                # Pumped on a background thread rather than iterated on
                # directly here, so that a stuck pipe can never by itself
                # block the timeout below from taking effect.
                def _pump_stdout(p=proc):
                    try:
                        for line in p.stdout:
                            stripped = line.rstrip()
                            self._log(f"[mastodon] {stripped}")
                            friendly = _mastodon_friendly_summary(stripped)
                            if friendly is not None:
                                self._log(f"[mastodon] {xml_path.stem}: {friendly}")
                            last_activity[0] = time.monotonic()
                            _note_if_completed(line)
                    except Exception:
                        pass
                reader = threading.Thread(target=_pump_stdout, daemon=True)
                reader.start()

            # Polled rather than a single flat proc.wait() so stdout can be
            # pumped concurrently and the heartbeat below can show the pass
            # is still being watched -- but there's no automatic timeout
            # here: the loop just keeps checking every
            # MASTODON_POLL_INTERVAL_SEC until the process actually exits on
            # its own, however long that takes. (A previous version of this
            # function auto-killed a pass after a period of inactivity, to
            # work around a known Windows quirk where Fiji's native launcher
            # sometimes doesn't exit even after the script it spawned has
            # finished -- github.com/imagej/imagej-launcher#47. Removed at
            # the user's request: no automatic "treat as stuck" behavior:
            # let Fiji run as long as it needs. The manual Stop Tracking
            # button, see _kill_active_tracking_processes, is unaffected --
            # it kills the process directly and independently of this loop.)
            start_time = time.monotonic()
            last_heartbeat = start_time
            while True:
                try:
                    proc.wait(timeout=MASTODON_POLL_INTERVAL_SEC)
                    break  # exited normally
                except subprocess.TimeoutExpired:
                    pass
                now = time.monotonic()
                if resolved_log.is_file():
                    try:
                        size_now = resolved_log.stat().st_size
                        if size_now != log_size_before:
                            try:
                                with open(resolved_log, "r") as f:
                                    f.seek(log_size_before)
                                    _note_if_completed(f.read())
                            except OSError:
                                pass
                            log_size_before = size_now
                            last_activity[0] = now
                            self._log(f"[mastodon-watchdog] {resolved_log.name} grew -- "
                                      f"treating as activity, idle timer reset.")
                    except OSError:
                        pass
                if resolved_mastodon.is_file():
                    try:
                        mtime_now = resolved_mastodon.stat().st_mtime
                        if mtime_now != mastodon_mtime_before:
                            mastodon_mtime_before = mtime_now
                            last_activity[0] = now
                            self._log(f"[mastodon-watchdog] {resolved_mastodon.name}'s mtime "
                                      f"changed -- treating as activity, idle timer reset. (If "
                                      f"this keeps appearing every poll with no matching "
                                      f"detection/linking/save output above, something other "
                                      f"than this tracking pass may be touching that file -- "
                                      f"e.g. antivirus or backup software on a network drive.)")
                    except OSError:
                        pass
                # A quiet heartbeat (not tied to any activity) so a long-running pass
                # started from the Watch Folder loop is visibly still being watched
                # rather than just going silent for minutes at a time. Only makes
                # sense there -- a manual "Run Mastodon Now"/"...Now (all)" pass
                # already has its own visible button state (disabled while running)
                # and isn't something left unattended for a long background stretch
                # the same way a watch session is, so it's suppressed there to avoid
                # just being periodic noise in the log.
                if self.watch_thread is not None and now - last_heartbeat >= 60:
                    last_heartbeat = now
                    self._log(f"[mastodon-watchdog] still waiting on {xml_path.name} "
                              f"({now - last_activity[0]:.0f}s since last observed activity) "
                              f"-- no automatic timeout, will keep waiting until it exits.")
                # NOT a general inactivity timeout: only starts counting once
                # the script's own output already confirmed the actual work
                # is done -- but "done" isn't necessarily "finished for
                # good": interpolateMissingSpots's "Interpolate missing
                # spots" step (and, in principle, anything else added after
                # the "Tracked timepoints"/"Nothing new to track" line in
                # mastodon_tracker.py's main() in the future) runs
                # AFTER that line is logged, so it starts life already
                # inside this countdown. Gating on last_activity (bumped by
                # the SAME stdout/log-growth/mtime signals already logged
                # above as "...treating as activity, idle timer reset.")
                # rather than the fixed script_completed_at moment makes
                # that log message actually true: genuine continued output
                # from a slow interpolation pass keeps pushing the kill
                # back, and it only fires once BOTH completion was seen AND
                # nothing has happened for a full MASTODON_LAUNCHER_GRACE_SEC
                # since -- see MASTODON_LAUNCHER_GRACE_SEC above for the full
                # story on why this exists and what it's built on
                # (_kill_process_tree, the same tree-kill the Stop Tracking
                # button already uses).
                if (script_completed_at[0] is not None
                        and now - last_activity[0] > MASTODON_LAUNCHER_GRACE_SEC):
                    self._log(f"[mastodon-watchdog] {xml_path.name}'s tracking pass finished "
                              f"{now - script_completed_at[0]:.0f}s ago and nothing further has "
                              f"happened for {now - last_activity[0]:.0f}s, but the Fiji process "
                              f"still hasn't exited -- killing it now (and its child process(es), "
                              f"if any) so the pipeline isn't blocked waiting on it.")
                    self._kill_process_tree(proc)
                    try:
                        proc.wait(timeout=10)
                    except subprocess.TimeoutExpired:
                        pass
                    break
            if reader is not None:
                reader.join(timeout=5)

            # See mastodon_tracker.py's comment near the top of its
            # main() for why this waits until here (right after the process
            # is confirmed to have fully exited) rather than being deleted
            # from inside the script itself.
            self._cleanup_bdv_settings_xml(xml_path)

            with self._mastodon_proc_lock:
                stopped_by_user = proc in self._mastodon_stop_requested

            if stopped_by_user:
                self._log(f"Mastodon tracking for {xml_path.name} was stopped.")
            elif proc.returncode != 0:
                self._log(f"Mastodon tracking for {xml_path.name} exited with code {proc.returncode}.")

            if resolved_log.is_file():
                with open(resolved_log, "r") as f:
                    f.seek(log_size_before)
                    new_lines = f.read()
                _note_if_completed(new_lines)
                if new_lines.strip():
                    self._log(f"--- {resolved_log.name} (written by the script itself, "
                              f"independent of the above console capture) ---")
                    for line in new_lines.splitlines():
                        self._log(f"[mastodon-log] {line}")
                elif write_log and not stopped_by_user and proc.returncode != 0:
                    self._log(f"{resolved_log.name} was not updated either -- the script likely "
                              f"never started running. Try running the command logged above "
                              f"directly in a Command Prompt to see the real error/output.")
            elif write_log and not stopped_by_user and proc.returncode != 0:
                self._log(f"No {resolved_log.name} was ever created -- the script never started. "
                          f"Try running the command logged above directly in a Command Prompt to "
                          f"see what actually happens.")

            # Eligible for cropping if the process exited cleanly, or if the
            # script's own output already confirmed the tracking pass itself
            # finished (script_completed) -- the latter covers cases where
            # _maybe_trigger_crop already fired live, the moment the
            # completion line was first seen, well before the process
            # finished exiting (there's no reason to wait for that just to
            # start a crop that only needs the CSV, already flushed and
            # closed by then). This call is only a fallback for the rare
            # case nothing could be detected live (e.g. hidden desktop with
            # "Log file" off, so neither stdout nor log growth was ever
            # visible to check).
            crop_eligible = not stopped_by_user and (proc.returncode == 0 or script_completed[0])
            if crop_eligible:
                _maybe_trigger_crop()
        except Exception:
            self._log(f"ERROR running Mastodon tracking for {xml_path.name}:\n" + traceback.format_exc())
        finally:
            if proc is not None:
                with self._mastodon_proc_lock:
                    self._mastodon_procs.discard(proc)
                    self._mastodon_stop_requested.discard(proc)
            self.after(0, self._update_mastodon_stop_button)
            if not keep_params_json:
                try:
                    params_json_path.unlink(missing_ok=True)
                except Exception:
                    pass
            if private_tmp_dir is not None:
                shutil.rmtree(private_tmp_dir, ignore_errors=True)

    def _update_mastodon_stop_button(self):
        with self._mastodon_proc_lock:
            active = bool(self._mastodon_procs)
        self.stop_tracking_btn.configure(state='normal' if active else 'disabled')

    def _kill_active_tracking_processes(self, reason):
        """Kills every currently-running Mastodon/Fiji tracking subprocess
        (there can be more than one at once if "Max files converting at
        once" > 1). Used by the dedicated Stop Tracking button, and as a
        courtesy from the main Stop button too, so a user who just reaches
        for the familiar Stop button isn't left waiting out a tracking pass
        that button doesn't otherwise touch."""
        self._mastodon_run_now_all_stop_event.set()  # stop a "Run Mastodon Now" batch
                                                       # pass from starting its next file
        with self._mastodon_proc_lock:
            procs = list(self._mastodon_procs)
        if not procs:
            return
        self._log(f"{reason} -- also stopping {len(procs)} running Mastodon tracking "
                  f"process(es).")
        for proc in procs:
            with self._mastodon_proc_lock:
                self._mastodon_stop_requested.add(proc)
            try:
                self._kill_process_tree(proc)
            except Exception:
                pass

    def _stop_tracking_clicked(self):
        self._kill_active_tracking_processes("Stop Tracking requested")

    def _build_bottom_bar(self, parent):
        bottom = ttk.Frame(parent)
        bottom.pack(fill='both', expand=True)

        btn_row = ttk.Frame(bottom)
        btn_row.pack(fill='x')
        # Same green as the "Track new timepoints with Mastodon (Fiji)"
        # checkbox text (MastodonGreen.TCheckbutton) for Convert/Start
        # watching, and a light orange for the Stop buttons -- plain
        # tk.Button here (not ttk.Button) since ttk buttons ignore custom
        # colors under several native themes (e.g. Windows' "vista"),
        # while tk.Button's bg/fg always show.
        #
        # Tk buttons have no real alpha channel, so "50% transparent" is
        # faked by blending the color 50/50 toward the frame's own
        # background (_blend_hex_colors) -- the same result a genuinely
        # translucent button would give sitting on that background.
        _bg_behind_btns = _resolve_tk_color(
            btn_row, ttk.Style().lookup("TFrame", "background") or "#f0f0f0")
        _START_BG = _blend_hex_colors("#4C8C2B", _bg_behind_btns, 0.5)
        _STOP_BG = _blend_hex_colors("#FFB74D", _bg_behind_btns, 0.5)
        _START_FG = _STOP_FG = "#000000"
        _btn_kwargs = dict(relief='raised', padx=10, pady=4, font=("TkDefaultFont", 9, "bold"))
        # Kept on self so it isn't garbage-collected (Tk only holds a weak
        # reference to images set via a widget's `image` option).
        self._play_icon = tk.PhotoImage(data=_PLAY_ICON_PNG_B64)
        self.start_btn = tk.Button(btn_row, text=" Convert", image=self._play_icon,
                                    compound='left', command=self._start_clicked,
                                    bg=_START_BG, fg=_START_FG,
                                    activebackground=_START_BG, activeforeground=_START_FG,
                                    disabledforeground="#888888", **_btn_kwargs)
        self.start_btn.pack(side='left', padx=4)
        self.stop_btn = tk.Button(btn_row, text="\u25a0 Stop watching", command=self._stop_clicked,
                                   state='disabled', bg=_STOP_BG, fg=_STOP_FG,
                                   activebackground=_STOP_BG, activeforeground=_STOP_FG,
                                   disabledforeground="#888888", **_btn_kwargs)
        self.stop_btn.pack(side='left', padx=4)
        self.check_now_btn = ttk.Button(btn_row, text="\u21bb Check now",
                                         command=self._check_now_clicked, state='disabled',
                                         padding=(10, 4))
        self.check_now_btn.pack(side='left', padx=4)
        self.stop_tracking_btn = tk.Button(btn_row, text="\u25a0 Stop Tracking",
                                            command=self._stop_tracking_clicked, state='disabled',
                                            bg=_STOP_BG, fg=_STOP_FG,
                                            activebackground=_STOP_BG, activeforeground=_STOP_FG,
                                            disabledforeground="#888888", **_btn_kwargs)
        self.stop_tracking_btn.pack(side='left', padx=4)
        self.status_var = tk.StringVar(value="Idle")
        ttk.Label(btn_row, textvariable=self.status_var).pack(side='left', padx=12)
        self.next_scan_var = tk.StringVar(value="")
        ttk.Label(btn_row, textvariable=self.next_scan_var, foreground="#555").pack(side='left', padx=4)

        convert_progress_row = ttk.Frame(bottom)
        convert_progress_row.pack(fill='x')
        self.convert_progress_label_var = tk.StringVar(value="")
        ttk.Label(convert_progress_row, textvariable=self.convert_progress_label_var).pack(
            side='left', padx=(4, 0))
        self.convert_progress_bar = ttk.Progressbar(convert_progress_row, orient='horizontal',
                                                     mode='determinate', maximum=1, value=0)
        # Not packed yet -- _update_convert_progress_ui shows it (and the
        # label above) only while at least one file is actually converting,
        # same as the longest-track crop's progress bar on the Mastodon
        # tab -- except this one lives here, in the always-visible bottom
        # bar, rather than on one specific tab, since conversion (unlike
        # cropping) is the main thing this whole app does and is worth
        # seeing regardless of which tab happens to be open.

        self.log_text = tk.Text(bottom, height=8, state='disabled', wrap='word', padx=8, pady=4)
        self.log_text.pack(side='left', fill='both', expand=True, pady=(6, 0))
        scroll = ttk.Scrollbar(bottom, command=self.log_text.yview)
        scroll.pack(side='right', fill='y', pady=(6, 0))
        self.log_text['yscrollcommand'] = scroll.set
        # Used by _log_popup (in place of messagebox popups) and by
        # _help_button ("?" buttons) -- see _poll_log_queue. log_success is
        # applied automatically (not by any caller) when a line's own text
        # matches _LOG_SUCCESS_RE.
        self.log_text.tag_configure('log_help', foreground='crimson')
        self.log_text.tag_configure('log_error', foreground='#cc5500')
        self.log_text.tag_configure('log_warning', foreground='#b8860b')
        self.log_text.tag_configure('log_success', foreground='#2e7d32')

    def _on_tab_changed(self, event=None):
        """Keeps self.mode in sync with which of the two mode-defining tabs
        (Input/Output vs Watch Folder) is active -- but only those two;
        visiting Calibration/ROI/Advanced to tweak a setting doesn't reset
        whichever mode was last chosen, since those are mode-agnostic and a
        user very reasonably might hop over to one mid-setup for either mode.

        The Mastodon Tracking tab is deliberately NOT treated as mode-
        agnostic the same way: it has its own dedicated "Run Mastodon Now"
        button for anything tracking-related, so the main Convert/Start
        watching button has no real business on that tab at all. Without
        this, visiting it while "folder" mode was last selected (i.e. the
        Watch Folder tab was used earlier in the session) left the main
        button reading "Start watching" while looking at a completely
        unrelated tab -- confusing, and also a real mismatch: clicking it
        there would actually start watching, not "convert" despite the tab
        having nothing to do with either. So landing on this tab forces the
        mode back to "file" (exactly like visiting the Input/Output tab
        does), and leaving it doesn't restore whatever mode was active
        before -- same as picking "file" mode anywhere else, the user just
        goes back to "3. Watch Folder" to pick "folder" mode again if
        that's what they actually want next."""
        current = self.notebook.select()
        if current == str(self.watch_tab):
            self.mode.set("folder")
        elif current in (str(self.input_tab), str(self.mastodon_tab)):
            self.mode.set("file")
        is_folder = self.mode.get() == "folder"
        self.start_btn.configure(text=" Start watching" if is_folder else " Convert")
        self.stop_btn.configure(text="\u25a0 Stop watching" if is_folder else "\u25a0 Stop Converting")

    # ------------------------------------------------------ modify xml only --
    def _open_modify_xml_dialog(self):
        dlg = tk.Toplevel(self)
        dlg.title("Modify existing XML -- flip tile or channel")
        dlg.geometry("720x360")
        dlg.minsize(680, 340)
        dlg.resizable(True, True)
        dlg.columnconfigure(1, weight=1)
        dlg.transient(self)
        pad = {'padx': 6, 'pady': 4}

        xml_var = tk.StringVar()
        axis_var = tk.StringVar(value="channel")
        dropdown_var = tk.StringVar()
        manual_var = tk.StringVar()
        output_var = tk.StringVar()
        # {axis: [(id, name), ...]}, filled in once the XML is read
        available = {"channel": [], "tile": []}

        ttk.Label(dlg, text="Existing BigStitcher XML:").grid(row=0, column=0, sticky='e', **pad)
        ttk.Entry(dlg, textvariable=xml_var, width=46).grid(row=0, column=1, columnspan=2, sticky='ew', **pad)
        ttk.Button(dlg, text="Browse...", command=lambda: browse_xml()).grid(row=0, column=3, **pad)

        ttk.Label(dlg, text="Flip by:").grid(row=1, column=0, sticky='e', **pad)
        axis_frame = ttk.Frame(dlg)
        axis_frame.grid(row=1, column=1, columnspan=2, sticky='w', **pad)
        ttk.Radiobutton(axis_frame, text="Channel", variable=axis_var, value="channel",
                        command=lambda: refresh_dropdown()).pack(side='left')
        ttk.Radiobutton(axis_frame, text="Tile", variable=axis_var, value="tile",
                        command=lambda: refresh_dropdown()).pack(side='left', padx=(12, 0))
        self._help_button(axis_frame,
                          "Mirrors the picked channel(s)/tile(s) horizontally and aligns them "
                          "onto their reference (non-flipped) view -- for dual-camera setups "
                          "where one camera's image comes out mirrored relative to the other, "
                          "even though both see the same field of view.").pack(
            side='left', padx=(12, 0))

        ttk.Label(dlg, text="Available:").grid(row=2, column=0, sticky='e', **pad)
        dropdown = ttk.Combobox(dlg, textvariable=dropdown_var, width=40, state="readonly")
        dropdown.grid(row=2, column=1, columnspan=2, sticky='w', **pad)

        ttk.Label(dlg, text="Or type ids/names manually (comma-separated,\nfor flipping more than one at once):",
                  justify='left').grid(row=3, column=0, sticky='ne', **pad)
        ttk.Entry(dlg, textvariable=manual_var, width=30).grid(row=3, column=1, sticky='w', **pad)

        ttk.Separator(dlg, orient='horizontal').grid(row=4, column=0, columnspan=4, sticky='ew', pady=8)

        ttk.Label(dlg, text="Save as (blank = overwrite the XML above):").grid(
            row=5, column=0, sticky='e', **pad)
        ttk.Entry(dlg, textvariable=output_var, width=34).grid(row=5, column=1, sticky='ew', **pad)

        def browse_output():
            path = filedialog.asksaveasfilename(defaultextension=".xml",
                                                 filetypes=[("BigStitcher XML", "*.xml")])
            if path:
                output_var.set(path)
        ttk.Button(dlg, text="Browse...", command=browse_output).grid(row=5, column=2, sticky='w', **pad)

        status_var = tk.StringVar(value="")
        ttk.Label(dlg, textvariable=status_var, foreground="#555", wraplength=560,
                  justify='left').grid(row=6, column=0, columnspan=4, sticky='w', **pad)

        def refresh_dropdown():
            items = available[axis_var.get()]
            dropdown['values'] = [f"{i}: {name}" for i, name in items]
            dropdown_var.set(dropdown['values'][0] if dropdown['values'] else "")

        def browse_xml():
            path = filedialog.askopenfilename(filetypes=[("BigStitcher XML", "*.xml"), ("All files", "*.*")])
            if not path:
                return
            xml_var.set(path)
            try:
                channels, tiles = core.list_xml_channels_and_tiles(path)
            except Exception as exc:
                status_var.set(f"Could not read channels/tiles from this XML: {exc}")
                self._log(f"Modify XML: could not read '{Path(path).name}' ({exc})")
                available["channel"], available["tile"] = [], []
                dropdown['values'] = []
                dropdown_var.set("")
                return
            available["channel"], available["tile"] = channels, tiles
            status_var.set(f"Found {len(channels)} channel(s), {len(tiles)} tile(s) in this XML.")
            refresh_dropdown()

        def run_it():
            xml_path = xml_var.get().strip()
            if not xml_path or not Path(xml_path).is_file():
                self._log_popup("No XML", "Pick a valid BigStitcher .xml file first.", kind='error')
                return
            spec = manual_var.get().strip()
            if not spec:
                sel = dropdown_var.get().strip()
                spec = sel.split(":", 1)[0].strip() if sel else ""
            if not spec:
                self._log_popup("No target", "Pick something from the dropdown, or type "
                                                   "ids/names manually.", kind='error')
                return
            try:
                out_path, n_updated = core.flip_existing_xml(
                    xml_path, spec, axis=axis_var.get(),
                    output_path=output_var.get().strip() or None)
            except Exception as exc:
                self._log(f"Modify XML: failed ({exc})")
                self._log_popup("Failed", str(exc), kind='error')
                return
            status_var.set(f"Updated {n_updated} view registration(s) -> {out_path}")
            self._log(f"Modified XML: updated {n_updated} view registration(s) in {out_path}")

        ttk.Button(dlg, text="Apply", command=run_it).grid(row=7, column=1, sticky='w', **pad)
        ttk.Button(dlg, text="Close", command=dlg.destroy).grid(row=7, column=2, sticky='w', **pad)

    # ------------------------------------------------------------- browse --
    def _browse_folder(self):
        path = filedialog.askdirectory()
        if path:
            self.input_folder_var.set(path)

    def _browse_output_dir(self):
        path = filedialog.askdirectory()
        if path:
            self.output_dir_var.set(path)

    # ------------------------------------------------------------- detect --
    def _detect_calibration(self):
        """The Input/Output tab's 'Read Metadata (first ticked)' button:
        inspects the first ticked item in the input queue, or the first one
        queued if none is ticked. Pops up a dialog on failure since the user
        explicitly asked for this."""
        ticked = self._ticked_inputs()
        if ticked:
            target_str = ticked[0]
        elif self.input_queue:
            target_str = self.input_queue[0]
        else:
            self._log_popup("No input", "Add at least one file or folder to the queue first "
                                              "(Input / Output tab).", kind='error')
            return
        self._run_detect_metadata(target_str)

    def _detect_calibration_from_dropdown(self):
        """The Calibration & ROI tab's 'Detect metadata' button: inspects
        whichever file is picked in that tab's dropdown, falling back to
        the first ticked (or first queued) file if nothing's picked there."""
        target_str = self._selected_calib_path()
        if target_str is None:
            ticked = self._ticked_inputs()
            target_str = ticked[0] if ticked else (self.input_queue[0] if self.input_queue else None)
        if target_str is None:
            self._log_popup("No input", "Add at least one file or folder to the queue first "
                                              "(Input / Output tab).", kind='error')
            return
        self._run_detect_metadata(target_str)

    def _run_detect_metadata(self, target_str):
        target = _decode_queue_entry(target_str)
        if isinstance(target, Path) and not target.exists():
            self._log_popup("No input", f"'{target}' no longer exists.", kind='error')
            return
        self._log(f"Reading metadata: {target.name} ...")
        self._start_detection(target, silent=False)

    def _start_detection(self, path, silent):
        """Kick off metadata detection on a background thread -- opening a CZI
        and scanning its subblock directory can take a while on a large file
        or a slow network path, and must never block the GUI thread."""
        self._detect_generation += 1
        generation = self._detect_generation
        self.dataset_summary_var.set(f"Detecting metadata for {path.name} ...")
        self.timepoint_count_var.set("")
        self.read_metadata_btn1.configure(state='disabled')
        self.read_metadata_btn2.configure(state='disabled')
        # read Tkinter state here, on the GUI thread -- never touch widgets/vars
        # from inside the background thread itself
        order_override = self.order_var.get().strip() or None
        threading.Thread(target=self._run_detection_thread,
                          args=(path, silent, generation, order_override), daemon=True).start()

    def _inspect_target(self, target, order_override):
        """Opens and inspects `target` (a real Path or an Nd2SeriesTarget),
        returning its DatasetInfo. Raises ValueError (or whatever core's
        inspect_* functions raise) with a human-readable message on
        failure. Meant to run off the GUI thread -- opening a CZI or
        scanning a subblock directory can take a while on a large or
        remote file. Shared by _run_detection_thread (the "Detect
        metadata" buttons) and _run_crop_z_calc_thread (the crop tab's
        "Z (voxels)" "<" button) so both use the exact same file-type
        dispatch."""
        if isinstance(target, Nd2SeriesTarget):
            files = core.find_numbered_nd2_series(target.folder).get(target.series, {})
            if not files:
                raise ValueError(f"No files found for series '{target.series}' in '{target.folder}'.")
            nd2file = core.open_nd2(files[min(files)])
            info = core.inspect_nd2(nd2file)
            # The one representative file's own T size isn't the series'
            # length -- that's however many contiguous timepoints have
            # actually landed so far, same as core.convert() itself uses.
            info.n_t = core._contiguous_count_from_zero(files.keys())
            return info
        elif target.is_dir():
            if core._looks_like_luxendo_dir(target) or core._LUX_STACK_DIR_RE.match(target.name):
                raw_dir = core.find_luxendo_raw_dir(target)
                info, _setups = core.inspect_luxendo(raw_dir)
                return info
            if core._looks_like_ome_companion_dir(target):
                info, _runs = core.inspect_ome_companion(target)
                return info
            raise ValueError(f"'{target}' is a folder but doesn't look like a Luxendo dataset, an "
                              f"OME companion dataset ('Position <N>...' folders with a .ome file), or a "
                              f"numbered-ND2-series folder (files named "
                              f"Time#####_<series>[_Seq####].nd2).")
        elif target.suffix.lower() == ".czi":
            czi = core.open_czi(target)
            return core.inspect_czi(czi)
        elif target.suffix.lower() == ".nd2":
            nd2file = core.open_nd2(target)
            return core.inspect_nd2(nd2file)
        elif target.suffix.lower() in (".tif", ".tiff"):
            info, _tf, _series, _axes = core.inspect_tiff(target, order_override=order_override)
            return info
        else:
            raise ValueError("Unsupported input (expected .czi, .nd2, .tif/.tiff, a Luxendo dataset "
                              "folder, or a numbered-ND2-series folder)")

    def _run_detection_thread(self, target, silent, generation, order_override):
        """Runs off the GUI thread. Never touches Tkinter directly -- only
        puts results on detection_queue, which the GUI thread polls itself.
        `target` is either a real Path or an Nd2SeriesTarget."""
        old_stdout, old_stderr = sys.stdout, sys.stderr
        sys.stdout = sys.stderr = TextRedirector(self.log_queue)
        path_str = str(target)
        try:
            info = self._inspect_target(target, order_override)
        except Exception as exc:
            self.detection_queue.put((generation, silent, path_str, None, str(exc)))
            return
        finally:
            sys.stdout, sys.stderr = old_stdout, old_stderr
        self.detection_queue.put((generation, silent, path_str, info, None))

    def _calc_crop_z_from_xy(self):
        """The Mastodon tab's "Longest-track crop" section, "<" button:
        fetches the picked file's X pixel size and Z step and uses them,
        together with the CURRENT "Box size XY (voxels)" at the moment the
        button is pressed, to set "Z (voxels)". Purely on-demand -- editing
        "Box size XY (voxels)" afterward does NOT recalculate it again;
        press the button again to refresh it."""
        target_str = self._selected_crop_z_path()
        if target_str is None:
            ticked = self._ticked_inputs()
            target_str = ticked[0] if ticked else (self.input_queue[0] if self.input_queue else None)
        if target_str is None:
            self._log_popup("No input", "Add at least one file or folder to the queue first "
                                              "(Input/Output tab).", kind='error')
            return
        try:
            box_xy = int(float(self.mastodon_crop_size_xy_var.get()))
            if box_xy < 1:
                raise ValueError
        except (TypeError, ValueError):
            self._log_popup("Invalid box size", "\"Box size XY (voxels)\" must be a whole number "
                                                      "of at least 1.", kind='error')
            return
        target = _decode_queue_entry(target_str)
        if isinstance(target, Path) and not target.exists():
            self._log_popup("No input", f"'{target}' no longer exists.", kind='error')
            return
        self._log(f"Z (voxels) calc: reading metadata from {target.name} ...")
        self.crop_z_calc_btn.configure(state='disabled')
        order_override = self.order_var.get().strip() or None
        threading.Thread(target=self._run_crop_z_calc_thread,
                          args=(target, target_str, box_xy, order_override), daemon=True).start()

    def _run_crop_z_calc_thread(self, target, path_str, box_xy, order_override):
        """Runs off the GUI thread -- see _inspect_target. Puts its result
        on crop_z_calc_queue, which the GUI thread polls itself. `box_xy`
        is just carried through unchanged -- it's the XY box size read on
        the GUI thread at the moment the button was pressed, so the
        calculation uses that value even if the field gets edited again
        while metadata is still being read."""
        old_stdout, old_stderr = sys.stdout, sys.stderr
        sys.stdout = sys.stderr = TextRedirector(self.log_queue)
        try:
            info = self._inspect_target(target, order_override)
        except Exception as exc:
            self.crop_z_calc_queue.put((path_str, box_xy, None, str(exc)))
            return
        finally:
            sys.stdout, sys.stderr = old_stdout, old_stderr
        self.crop_z_calc_queue.put((path_str, box_xy, info, None))

    def _poll_crop_z_calc_queue(self):
        """Runs on the GUI thread only (scheduled via self.after from
        __init__). Drains any Z-voxels calc result left by
        _run_crop_z_calc_thread."""
        try:
            while True:
                path_str, box_xy, info, error = self.crop_z_calc_queue.get_nowait()
                self._apply_crop_z_calc_result(path_str, box_xy, info=info, error=error)
        except queue.Empty:
            pass
        self.after(150, self._poll_crop_z_calc_queue)

    def _apply_crop_z_calc_result(self, path_str, box_xy, info=None, error=None):
        self.crop_z_calc_btn.configure(state='normal')
        name = _decode_queue_entry(path_str).name
        if error is not None:
            self._log(f"Z (voxels) calc: {name} -- failed ({error})")
            self._log_popup("Could not inspect file", error, kind='error')
            return
        vx, _vy, vz = info.voxel_size_um
        if not vx or not vz:
            self._log_popup("No usable calibration",
                             f"'{name}' has no usable X pixel size or Z step in its metadata "
                             "(0 or missing) -- can't calculate \"Z (voxels)\" from it.",
                             kind='error')
            return
        z_voxels = max(1, round(box_xy * vx / vz))
        self.mastodon_crop_z_auto_var.set(False)
        self.mastodon_crop_size_z_var.set(str(z_voxels))
        self._log(f"Z (voxels) calc: {name} -- X pixel size {vx:g} \u00b5m, Z step {vz:g} \u00b5m, "
                   f"box {box_xy} -> Z (voxels) = {z_voxels}.")

    def _check_diameter_px(self):
        """Mastodon tab's "Check size in pixels..." button, next to
        "Estimated diameter": reads the first ticked/queued file's native
        calibration, applies the CURRENT XY downsampling setting to it
        (Input/Output tab) the same way the actual conversion does, and
        reports roughly how many pixels across that diameter ends up
        being -- so undersampling (too few pixels for the detector to
        find anything) can be caught before running a whole tracking
        pass. The diameter value itself is a physical (\u00b5m) size and
        never needs adjusting for downsampling -- see the "?" next to
        this button."""
        ticked = self._ticked_inputs()
        target_str = ticked[0] if ticked else (self.input_queue[0] if self.input_queue else None)
        if target_str is None:
            self._log_popup("No input", "Add at least one file or folder to the queue first "
                                              "(Input/Output tab).", kind='error')
            return
        try:
            diameter_um = float(self.mastodon_diameter_var.get())
            if diameter_um <= 0:
                raise ValueError
        except (TypeError, ValueError):
            self._log_popup("Invalid diameter", "\"Estimated diameter\" must be a positive "
                                                       "number.", kind='error')
            return
        downsample_factor, ds_err = self._get_downsample_xy_factor()
        if ds_err:
            self._log_popup("Invalid downsampling setting", ds_err, kind='error')
            return
        target = _decode_queue_entry(target_str)
        if isinstance(target, Path) and not target.exists():
            self._log_popup("No input", f"'{target}' no longer exists.", kind='error')
            return
        self._log(f"Diameter px check: reading metadata from {target.name} ...")
        self.diameter_px_check_label_var.set("checking...")
        order_override = self.order_var.get().strip() or None
        threading.Thread(target=self._run_diameter_px_check_thread,
                          args=(target, target_str, diameter_um, downsample_factor,
                                order_override), daemon=True).start()

    def _run_diameter_px_check_thread(self, target, path_str, diameter_um, downsample_factor,
                                       order_override):
        """Runs off the GUI thread -- see _inspect_target. Puts its result
        on diameter_px_check_queue, which the GUI thread polls itself."""
        old_stdout, old_stderr = sys.stdout, sys.stderr
        sys.stdout = sys.stderr = TextRedirector(self.log_queue)
        try:
            info = self._inspect_target(target, order_override)
        except Exception as exc:
            self.diameter_px_check_queue.put(
                (path_str, diameter_um, downsample_factor, None, str(exc)))
            return
        finally:
            sys.stdout, sys.stderr = old_stdout, old_stderr
        self.diameter_px_check_queue.put((path_str, diameter_um, downsample_factor, info, None))

    def _poll_diameter_px_check_queue(self):
        """Runs on the GUI thread only (scheduled via self.after from
        __init__). Drains any diameter-check result left by
        _run_diameter_px_check_thread."""
        try:
            while True:
                path_str, diameter_um, downsample_factor, info, error = \
                    self.diameter_px_check_queue.get_nowait()
                self._apply_diameter_px_check_result(path_str, diameter_um, downsample_factor,
                                                      info=info, error=error)
        except queue.Empty:
            pass
        self.after(150, self._poll_diameter_px_check_queue)

    def _apply_diameter_px_check_result(self, path_str, diameter_um, downsample_factor,
                                         info=None, error=None):
        name = _decode_queue_entry(path_str).name
        if error is not None:
            self.diameter_px_check_label_var.set("")
            self._log(f"Diameter px check: {name} -- failed ({error})")
            self._log_popup("Could not inspect file", error, kind='error')
            return
        vx, _vy, vz = info.voxel_size_um
        if not vx:
            self.diameter_px_check_label_var.set("")
            self._log_popup("No usable calibration",
                             f"'{name}' has no usable X pixel size in its metadata (0 or "
                             "missing) -- can't check diameter in pixels from it.", kind='error')
            return
        eff_xy_um = vx * downsample_factor
        diameter_px_xy = diameter_um / eff_xy_um
        # Isotropic resampling only ever adds/interpolates Z slices to match
        # whatever the (post-downsample) XY pixel size already is -- it
        # never makes sampling coarser, so it's reported here for
        # completeness rather than because it could itself cause
        # undersampling the way XY downsampling can.
        if self.isotropic_var.get():
            eff_z_um, z_note = eff_xy_um, " (isotropic, matches XY)"
        elif vz:
            eff_z_um, z_note = vz, ""
        else:
            eff_z_um, z_note = None, ""
        msg = f"\u2248{diameter_px_xy:.1f} px in XY"
        diameter_px_z = None
        if eff_z_um:
            diameter_px_z = diameter_um / eff_z_um
            msg += f", {diameter_px_z:.1f} px in Z{z_note}"
        # Rough rule of thumb for a DoG/LoG-style blob detector, not a hard
        # cutoff -- comfortably enough pixels across the structure for the
        # detector's Gaussian kernels to actually resolve it, rather than a
        # guarantee of success either side of it.
        warn = diameter_px_xy < 4 or (diameter_px_z is not None and diameter_px_z < 3)
        self.diameter_px_check_label_var.set(("\u26a0 " if warn else "\u2713 ") + msg)
        self.diameter_px_check_label.configure(foreground="#b0413e" if warn else "#2e7d32")
        ds_note = (f", downsampled {downsample_factor:g}x to {eff_xy_um:g} \u00b5m/px"
                   if downsample_factor != 1 else "")
        warn_note = ("  This is quite small for reliable blob detection -- consider a larger "
                     "diameter estimate, less downsampling, or confirming detection actually "
                     "finds spots on this file before running a full tracking pass."
                     if warn else "")
        self._log(f"Diameter px check: {name} -- native X pixel size {vx:g} \u00b5m{ds_note} "
                  f"-> {msg}.{warn_note}")

    def _poll_detection_queue(self):
        """Runs on the GUI thread only (scheduled via self.after from __init__).
        Drains any detection results left by background threads."""
        try:
            while True:
                generation, silent, path_str, info, error = self.detection_queue.get_nowait()
                self._apply_detection_result(generation, silent, path_str, info=info, error=error)
        except queue.Empty:
            pass
        self.after(150, self._poll_detection_queue)

    def _apply_detection_result(self, generation, silent, path_str, info=None, error=None):
        """Runs on the GUI thread (scheduled via self.after). Discards stale
        results if the user picked a different file before this one finished."""
        if generation != self._detect_generation:
            return
        if not self.busy and self.watch_thread is None:
            self.read_metadata_btn1.configure(state='normal')
            self.read_metadata_btn2.configure(state='normal')
        if error is not None:
            self.timepoint_count_var.set("")
            if path_str in self.file_check_vars:
                self.file_calibration[path_str] = (False, False, None, None, None)
                self._update_row_status(path_str)
            self._log(f"Read metadata: {_decode_queue_entry(path_str).name} -- failed ({error})")
            if silent:
                self.dataset_summary_var.set(f"Could not read this file: {error}")
            else:
                self._log_popup("Could not inspect file", error, kind='error')
            return
        vx, vy, vz = info.voxel_size_um
        self.px_x_var.set(f"{vx:g}")
        self.px_y_var.set(f"{vy:g}")
        self.px_z_var.set(f"{vz:g}")
        self.dataset_summary_var.set(str(info))
        self.channel_names_var.set(
            "Channels: " + ", ".join(f"{i}={name}" for i, name in enumerate(info.channel_names)))
        if info.n_t == 1:
            self.timepoint_count_var.set("this file has 1 timepoint")
        else:
            self.timepoint_count_var.set(f"this file has {info.n_t} timepoints (valid indices: 0-{info.n_t - 1})")
        if path_str in self.file_check_vars:
            self.file_calibration[path_str] = (info.pixel_size_found, info.pixel_size_ambiguous_unit, vx, vy, vz)
            self._update_row_status(path_str)
        self._log(f"Read metadata: {_decode_queue_entry(path_str).name} -- success.")

    # --------------------------------------------------------------- log --
    _LOG_SUCCESS_RE = re.compile(r'\b(success\w*|complet\w*|finished|done)\b', re.IGNORECASE)

    def _filter_verbose(self, text):
        """Strips lines matching _VERBOSE_ONLY_RE out of `text` (which may be
        a single line or a multi-line blob, since TextRedirector.write() can
        hand over several print()'d lines in one call). Returns the filtered
        text, or None if nothing in it should be shown. A no-op (returns
        `text` unchanged) whenever "Show full console output" is ticked."""
        if self.verbose_console_var.get():
            lines = text.splitlines(True)
            if lines:
                self._log_last_line_blank = not lines[-1].strip()
            return text
        kept = []
        for ln in text.splitlines(True):
            if _VERBOSE_ONLY_RE.search(ln):
                continue  # a hidden line -- not blank-line bookkeeping
            is_blank = not ln.strip()
            if is_blank and self._log_last_line_blank:
                continue  # collapse runs of blank spacer lines left behind
                          # once the messages around them get hidden
            kept.append(ln)
            self._log_last_line_blank = is_blank
        if not kept:
            return None
        return "".join(kept)

    def _poll_log_queue(self):
        try:
            while True:
                item = self.log_queue.get_nowait()
                # Plain strings come from TextRedirector (core.convert()'s
                # own stdout/stderr); (msg, tag) tuples come from self._log
                # -- tag is one of the names configured in _build_bottom_bar
                # (or None for a plain line), e.g. 'log_help' for "?" button
                # text or 'log_error'/'log_warning' for what used to be
                # messagebox popups (see _log_popup).
                if isinstance(item, tuple):
                    line, tag = item
                else:
                    line, tag = item, None
                # Errors/warnings raised through _log_popup always stay
                # visible regardless of the verbosity setting -- only the
                # high-volume raw chatter is ever candidate for hiding.
                if tag not in ('log_error', 'log_warning'):
                    filtered = self._filter_verbose(line)
                    if filtered is None:
                        continue
                    line = filtered
                if tag is None and self._LOG_SUCCESS_RE.search(line):
                    tag = 'log_success'
                text = line if line.endswith("\n") else line + "\n"
                self.log_text.configure(state='normal')
                if tag:
                    self.log_text.insert('end', text, tag)
                else:
                    self.log_text.insert('end', text)
                self.log_text.see('end')
                self.log_text.configure(state='disabled')
        except queue.Empty:
            pass
        self.after(150, self._poll_log_queue)

    def _log(self, msg, tag=None):
        self.log_queue.put((msg, tag))

    def _log_popup(self, title, message, kind='info'):
        """Used in place of messagebox.showinfo/showerror/showwarning --
        writes to the log console at the bottom instead of opening a dialog
        that has to be closed. `kind` picks both the prefix and the color:
        'error' -> red, 'warning' -> orange, 'info' (default) -> plain."""
        prefix = {'error': 'ERROR', 'warning': 'WARNING'}.get(kind, 'INFO')
        tag = {'error': 'log_error', 'warning': 'log_warning'}.get(kind)
        text = f"{prefix}: {title} -- {message}" if title else f"{prefix}: {message}"
        self._log(text, tag=tag)

    # ------------------------------------------------------------ options --
    def _gather_options(self):
        """Read all GUI fields into the kwargs core.convert() expects.
        Returns (kwargs, error_message); error_message is None on success."""
        def opt_float(var):
            s = var.get().strip()
            return float(s) if s else None

        def opt_int(var, default):
            s = var.get().strip()
            return int(s) if s else default

        def opt_range(start_var, end_var, name):
            s, e = start_var.get().strip(), end_var.get().strip()
            if not s and not e:
                return None
            if not s or not e:
                raise ValueError(f"{name}: fill in both start and end, or leave both blank")
            if self.roi_bigstitcher_var.get():
                return [_parse_coord(s), _parse_coord(e)]
            return [int(_parse_coord(s)), int(_parse_coord(e))]

        try:
            px = (opt_float(self.px_x_var), opt_float(self.px_y_var), opt_float(self.px_z_var))
            if any(v is not None for v in px) and any(v is None for v in px):
                raise ValueError("fill in all three of X/Y/Z pixel size, or leave all three blank")
            pixel_size = px if px[0] is not None else None

            downsample_xy_factor, ds_err = self._get_downsample_xy_factor()
            if ds_err:
                raise ValueError(ds_err)

            kwargs = dict(
                output_dir=self.output_dir_var.get().strip() or None,
                subfolder=self.subfolder_var.get(),
                pyramid_levels=opt_int(self.pyramid_var, 3),
                chunk_z=opt_int(self.chunkz_var, 8),
                compressor_name=self.compressor_var.get(),
                compressor_level=opt_int(self.complevel_var, 3),
                order_override=self.order_var.get().strip() or None,
                n_c_override=opt_int(self.tiff_channels_var, None),
                n_z_override=opt_int(self.tiff_slices_var, None),
                n_t_override=opt_int(self.tiff_frames_var, None),
                pixel_size_override=pixel_size,
                timepoints_spec=self.timepoints_var.get().strip() or None,
                x_range_arg=opt_range(self.x_start_var, self.x_end_var, "X range"),
                y_range_arg=opt_range(self.y_start_var, self.y_end_var, "Y range"),
                z_range_arg=opt_range(self.z_start_var, self.z_end_var, "Z range"),
                roi_units="bigstitcher" if self.roi_bigstitcher_var.get() else "pixels",
                roi_bigstitcher_downsample=self._shared_roi_downsample(),
                workers=opt_int(self.workers_var, 1),
                xml_only=self.xml_only_var.get(),
                downsample_xy_factor=downsample_xy_factor,
                isotropic=self.isotropic_var.get(),
                split_tiles=self.split_tiles_var.get(),
                nd2_completion_marker=self.nd2_completion_marker_var.get(),
                interactive=False,   # the GUI is the confirmation step; never block on stdin
            )
            return kwargs, None
        except ValueError as exc:
            return None, str(exc)

    # ------------------------------------------------------------- start --
    def _start_clicked(self):
        if self.mode.get() == "folder":
            self._start_watching()
        else:
            self._start_batch()

    def _start_batch(self):
        if self.busy or self.watch_thread is not None:
            self._log_popup("Busy", "Already running -- wait for it to finish first.", kind='info')
            return
        ticked = self._ticked_inputs()
        if not ticked:
            self._log_popup("No input", "Tick at least one file or folder in the queue first.", kind='error')
            return
        kwargs, err = self._gather_options()
        if err:
            self._log_popup("Invalid settings", err, kind='error')
            return
        # Gathered once, here, on the GUI thread -- see _track_with_mastodon
        # for why it must not be re-read from the batch-conversion thread.
        mastodon_settings, mastodon_err = self._gather_mastodon_options()
        if mastodon_err:
            self._log_popup("Invalid settings", mastodon_err, kind='error')
            return
        self.convert_stop_event.clear()
        self.busy = True
        self.start_btn.configure(state='disabled')
        self.stop_btn.configure(state='normal')
        self.notebook.tab(self.watch_tab, state='disabled')
        self.read_metadata_btn1.configure(state='disabled')
        self.read_metadata_btn2.configure(state='disabled')
        self.status_var.set(f"Converting {len(ticked)} item(s) ...")
        # path_str -> kwargs, so each file gets its own manually-set pixel size
        # (if any) layered on top of the shared settings from the other tabs.
        per_file_kwargs = {p: self._kwargs_for_path(p, kwargs) for p in ticked}
        threading.Thread(target=self._run_batch_thread,
                          args=(ticked, per_file_kwargs, kwargs.get('workers', 1), mastodon_settings),
                          daemon=True).start()

    def _kwargs_for_path(self, path_str, base_kwargs):
        """Layers this file's manual pixel-size and/or timepoints overrides
        (from "Set Pixel Size for Ticked File(s)..." / "Set Timepoints for
        Ticked File(s)..."), if any, on top of the shared settings."""
        kw = dict(base_kwargs)
        override = self.file_pixel_override.get(path_str)
        if override is not None:
            kw['pixel_size_override'] = override
        timepoints_override = self.file_timepoints_override.get(path_str)
        if timepoints_override is not None:
            kw['timepoints_spec'] = timepoints_override
        roi_override = self.file_roi_override.get(path_str)
        if roi_override is not None:
            # A per-file crop replaces the shared Spatial ROI completely for
            # this file -- an axis left blank in the per-file dialog means
            # "full range" here, not "fall back to the shared setting", so
            # what the dialog shows is exactly what this file gets.
            for ax in ('x', 'y', 'z'):
                r = roi_override.get(ax)
                kw[f'{ax}_range_arg'] = list(r) if r else None
            kw['roi_units'] = roi_override.get('units', 'pixels')
            kw['roi_bigstitcher_downsample'] = roi_override.get('bs_ds', 1.0)
        return kw

    def _run_batch_thread(self, path_strs, per_file_kwargs, total_workers, mastodon_settings):
        """Converts every ticked file. If there's more than one file and more
        than one worker available, files are converted concurrently -- e.g.
        6 workers and 6 files means all 6 run at once (each single-threaded
        internally); 6 workers and 3 files means 3 run at once, each using 2
        worker processes for its own views. With 1 worker (the default) this
        falls back to the original one-file-at-a-time behaviour."""
        old_stdout, old_stderr = sys.stdout, sys.stderr
        redirector = TextRedirector(self.log_queue, progress_hook=self._convert_progress_hook)
        sys.stdout = sys.stderr = redirector
        total = len(path_strs)
        total_workers = max(1, total_workers)
        n_parallel = min(total_workers, total) if total > 1 else 1
        per_file_workers = max(1, total_workers // n_parallel)
        try:
            if n_parallel <= 1:
                for i, path_str in enumerate(path_strs, start=1):
                    target = _decode_queue_entry(path_str)
                    if self.convert_stop_event.is_set():
                        self._log(f"Stopped -- {total - i + 1} item(s) left unconverted.")
                        break
                    self._log(f"=== Converting {target.name} ({i}/{total}) ===")
                    self.after(0, lambda i=i, target=target: self.status_var.set(
                        f"Converting {i}/{total}: {target.name} ..."))
                    self.after(0, lambda p=path_str: self._mark_file_unfinished(p))
                    try:
                        fkw = dict(per_file_kwargs[path_str])
                        fkw['append_mode'] = _auto_append_mode(target)
                        _res = _target_convert(target, stop_event=self.convert_stop_event, **fkw)
                        self._log(f"=== Finished {target.name} ({i}/{total}) ===")
                        self.after(0, lambda p=path_str: self._mark_file_finished(p))
                        for _zp, _xml_path in getattr(_res, 'outputs', [tuple(_res)]):
                            self._track_with_mastodon(_xml_path, mastodon_settings)
                    except Exception:
                        self._log(f"ERROR converting {target.name}:\n" + traceback.format_exc())
                    finally:
                        self._finish_convert_progress_thread()
                    if self.convert_stop_event.is_set():
                        self._log(f"Stopped after {target.name} -- {total - i} item(s) left unconverted.")
                        break
            else:
                self._log(f"Running up to {n_parallel} file(s) in parallel "
                          f"({per_file_workers} worker process(es) each) ...")
                self.after(0, lambda: self.status_var.set(
                    f"Converting {total} item(s), {n_parallel} in parallel ..."))
                remaining = {'n': total}
                remaining_lock = threading.Lock()

                def _convert_one(path_str):
                    target = _decode_queue_entry(path_str)
                    if self.convert_stop_event.is_set():
                        return
                    redirector.set_prefix(f"[{target.name}] ")
                    self._log(f"=== Converting {target.name} ===")
                    self.after(0, lambda p=path_str: self._mark_file_unfinished(p))
                    try:
                        file_kwargs = dict(per_file_kwargs[path_str])
                        file_kwargs['workers'] = per_file_workers
                        file_kwargs['append_mode'] = _auto_append_mode(target)
                        _res = _target_convert(target, stop_event=self.convert_stop_event, **file_kwargs)
                        self._log(f"=== Finished {target.name} ===")
                        self.after(0, lambda p=path_str: self._mark_file_finished(p))
                        for _zp, _xml_path in getattr(_res, 'outputs', [tuple(_res)]):
                            self._track_with_mastodon(_xml_path, mastodon_settings)
                    except Exception:
                        self._log(f"ERROR converting {target.name}:\n" + traceback.format_exc())
                    finally:
                        redirector.clear_prefix()
                        self._finish_convert_progress_thread()
                        with remaining_lock:
                            remaining['n'] -= 1
                            left = remaining['n']
                        self.after(0, lambda left=left: self.status_var.set(
                            f"Converting -- {left} item(s) left ..."))

                with ThreadPoolExecutor(max_workers=n_parallel) as executor:
                    list(executor.map(_convert_one, path_strs))
                if self.convert_stop_event.is_set():
                    self._log("Stopped -- some item(s) may be left unconverted.")
        finally:
            sys.stdout, sys.stderr = old_stdout, old_stderr
            self.busy = False
            with self._convert_progress_lock:
                self._convert_progress_tasks.clear()
            self.after(0, self._update_convert_progress_ui)
            self.after(0, lambda: self.start_btn.configure(state='normal'))
            self.after(0, lambda: self.stop_btn.configure(state='disabled'))
            self.after(0, lambda: self.notebook.tab(self.watch_tab, state='normal'))
            self.after(0, lambda: self.read_metadata_btn1.configure(state='normal'))
            self.after(0, lambda: self.read_metadata_btn2.configure(state='normal'))
            self.after(0, lambda: self.status_var.set("Idle"))

    def _stop_clicked(self):
        if self.mode.get() == "folder":
            self._stop_watching()
        else:
            self._stop_converting()

    def _check_now_clicked(self):
        """Skips the rest of the current wait and runs a scan immediately --
        the watch thread's wait loop polls this event every second (see
        _watch_loop), so this takes effect within ~1s rather than needing
        to wait out the configured interval."""
        if self.watch_thread is None:
            return
        self.watch_trigger_now_event.set()
        self.next_scan_var.set("Checking now ...")

    def _update_next_scan_label(self):
        """Polled on the GUI thread (like _poll_log_queue etc.) -- shows a
        live countdown to the next watch-folder scan, or "Checking now ..."
        while one is actually running. self.next_scan_at is written by the
        watch thread itself (see _watch_loop); reading a plain float here
        without a lock is fine, it's only ever used for display."""
        if self.watch_thread is None:
            self.next_scan_var.set("")
        else:
            next_at = self.next_scan_at
            if next_at is None:
                self.next_scan_var.set("Checking now ...")
            else:
                remaining = max(0, int(round(next_at - time.time())))
                mins, secs = divmod(remaining, 60)
                self.next_scan_var.set(
                    f"Next check in {mins:d}:{secs:02d}" if mins else f"Next check in {secs}s")
        self.after(500, self._update_next_scan_label)

    def _stop_converting(self):
        self.convert_stop_event.set()
        self.stop_btn.configure(state='disabled')
        self.status_var.set("Stopping -- finishing views already in progress ...")
        self._log("Stop requested -- finishing any views already in progress, then stopping.")
        self._kill_active_tracking_processes("Stop requested")

    def _start_watching(self):
        if self.busy or self.watch_thread is not None:
            self._log_popup("Busy", "Already running.", kind='info')
            return
        folder_str = self.input_folder_var.get().strip()
        if not folder_str:
            # Deliberately checked as a raw string BEFORE constructing a
            # Path -- Path("") silently normalizes to Path(".") (the
            # current working directory), which passes a plain .is_dir()
            # check (since that obviously exists), so an empty field would
            # otherwise slip through and start watching "." instead of
            # being caught here. Whatever "." happens to resolve to for
            # this process (not necessarily anywhere near the script, and
            # on Windows sometimes somewhere unexpected/access-restricted
            # entirely) is never what anyone actually meant to watch.
            self._log_popup("No folder", "Pick a folder to watch first.", kind='error')
            return
        folder = Path(folder_str)
        if not folder.is_dir():
            self._log_popup("No folder", "Pick a valid folder to watch first.", kind='error')
            return
        if not self.watch_enabled_var.get():
            self._log_popup("Not enabled", "Tick 'Automatically resave new files found "
                                                 "in this folder' first.", kind='error')
            return
        kwargs, err = self._gather_options()
        if err:
            self._log_popup("Invalid settings", err, kind='error')
            return
        # Gathered once, here, on the GUI thread -- see _track_with_mastodon
        # for why it must not be re-read from the watch/tracking threads.
        mastodon_settings, mastodon_err = self._gather_mastodon_options()
        if mastodon_err:
            self._log_popup("Invalid settings", mastodon_err, kind='error')
            return
        try:
            interval_raw = float(self.interval_var.get())
            if interval_raw <= 0:
                raise ValueError
        except ValueError:
            self._log_popup("Invalid interval", "Check interval must be a positive number.", kind='error')
            return
        interval_min = interval_raw / 60.0 if self.interval_unit_var.get() == "seconds" else interval_raw
        try:
            quiet_raw = float(self.quiet_period_var.get())
            if quiet_raw < 0:
                raise ValueError
        except ValueError:
            self._log_popup("Invalid value", "The quiet-time field must be zero or a positive number.", kind='error')
            return
        quiet_period = quiet_raw * 60.0 if self.quiet_period_unit_var.get() == "minutes" else quiet_raw
        try:
            max_concurrent_files = int(self.max_concurrent_files_var.get())
            if max_concurrent_files <= 0:
                raise ValueError
        except ValueError:
            self._log_popup("Invalid value", "\"Max files converting at once\" must be a positive whole number.", kind='error')
            return

        live_append = self.live_append_var.get()
        self.watch_stop_event.clear()
        self.watch_trigger_now_event.clear()
        self.next_scan_at = None
        self.last_seen_sizes = {}
        self.start_btn.configure(state='disabled')
        self.stop_btn.configure(state='normal')
        self.check_now_btn.configure(state='normal')
        self.notebook.tab(self.input_tab, state='disabled')
        self.read_metadata_btn1.configure(state='disabled')
        self.read_metadata_btn2.configure(state='disabled')
        mode_note = " (live-append mode)" if live_append else ""
        if max_concurrent_files > 1:
            mode_note += f", up to {max_concurrent_files} files at once"
        self.status_var.set(f"Watching every {interval_min:g} min{mode_note}")
        self._log(f"Started watching {folder} (every {interval_min:g} min){mode_note}")
        self.watch_thread = threading.Thread(
            target=self._watch_loop,
            args=(folder, kwargs, interval_min, quiet_period, live_append, max_concurrent_files,
                  mastodon_settings),
            daemon=True)
        self.watch_thread.start()

    def _stop_watching(self):
        self.watch_stop_event.set()
        self.watch_trigger_now_event.set()  # wake the wait loop immediately so it exits promptly
        self.stop_btn.configure(state='disabled')
        self.start_btn.configure(state='normal')
        self.check_now_btn.configure(state='disabled')
        self.next_scan_at = None
        self.notebook.tab(self.input_tab, state='normal')
        self.read_metadata_btn1.configure(state='normal')
        self.read_metadata_btn2.configure(state='normal')
        self.status_var.set("Idle")
        self._log("Stopped watching.")
        self._kill_active_tracking_processes("Stop requested")
        self.watch_thread = None

    def _watch_loop(self, folder, kwargs, interval_min, quiet_period, live_append=False,
                     max_concurrent_files=1, mastodon_settings=None):
        """Owns one ThreadPoolExecutor for the whole watch session so that,
        with max_concurrent_files > 1, a second (third, ...) file can start
        converting the moment it's detected and stable -- without waiting for
        an earlier file's conversion to finish first. Each submitted
        conversion still respects the 'Workers' setting for its own internal
        view-parallelism; max_concurrent_files x workers is the total worker
        process count in flight at once, so it's on the user to keep that
        product within what their machine/cluster actually has (the GUI
        reminds them of this next to the setting)."""
        old_stdout, old_stderr = sys.stdout, sys.stderr
        sys.stdout = sys.stderr = TextRedirector(self.log_queue, progress_hook=self._convert_progress_hook)
        executor = ThreadPoolExecutor(max_workers=max_concurrent_files)
        # Mastodon tracking gets its own executor, deliberately separate
        # from `executor` above: a tracking pass can block for a long time
        # (real detection+linking work, or -- on Windows -- the launcher-
        # hang quirk noted in _track_with_mastodon). If tracking ran inline
        # on the same conversion worker, that target would stay stuck in
        # `inflight` for the whole time, so a live-append dataset that just
        # got a missing timepoint filled back in wouldn't be rescanned/
        # re-converted again until tracking finally finished --
        # indistinguishable from the watcher having stalled entirely.
        # Running it here instead means a conversion's inflight slot frees
        # up the moment conversion itself is done, regardless of how long
        # the tracking pass that follows takes.
        #
        # Sized to max_concurrent_files, same as `executor` -- NOT capped
        # at 1. Different targets have entirely separate .mastodon/.xml
        # files, so there's nothing unsafe about several of their Fiji
        # instances running at once; capping this at 1 previously meant
        # one target stuck in the launcher-hang limbo (see
        # _track_with_mastodon) blocked tracking for every *other* target
        # too, for as long as it stayed stuck -- not just its own. Only the
        # SAME target is still ever restricted to one tracking pass at a
        # time -- see tracking_inflight/_submit_tracking below, which is
        # what actually needs to prevent two Fiji instances opening the
        # very same .mastodon project concurrently.
        tracking_executor = ThreadPoolExecutor(max_workers=max_concurrent_files)
        inflight = set()
        inflight_lock = threading.Lock()
        # Which xml_paths currently have a tracking pass queued or running
        # on tracking_executor -- see _submit_tracking. Keeps a slow pass
        # (or one stuck in the launcher-hang limbo _track_with_mastodon
        # guards against) from getting several more redundant submissions
        # for the very same target piled up behind it every scan, and --
        # now that tracking_executor allows more than one worker -- is also
        # what stops that same target from ever running two Fiji instances
        # on its one .mastodon project at once.
        tracking_inflight = set()
        tracking_inflight_lock = threading.Lock()
        try:
            while not self.watch_stop_event.is_set():
                # Consumed here (not after the scan) so exactly one extra
                # immediate scan happens per "Check now" click, whether it
                # landed while waiting (the common case) or during the scan
                # itself (a narrow window, but a click landing there should
                # still count rather than being silently swallowed).
                self.watch_trigger_now_event.clear()
                self.next_scan_at = None  # a scan is running right now
                try:
                    if live_append:
                        self._scan_and_process_live_append(folder, kwargs, quiet_period,
                                                            executor, inflight, inflight_lock,
                                                            tracking_executor, mastodon_settings,
                                                            tracking_inflight, tracking_inflight_lock)
                    else:
                        self._scan_and_process(folder, kwargs, quiet_period,
                                                executor, inflight, inflight_lock,
                                                tracking_executor, mastodon_settings,
                                                tracking_inflight, tracking_inflight_lock)
                except Exception:
                    # Per-file errors are already caught inside
                    # _convert_one_watched_file/_convert_one_live_append_file --
                    # this is for anything that goes wrong in the scan itself
                    # (listing the folder, checking a fingerprint, etc.).
                    # Without this, an uncaught exception here would silently
                    # kill this whole background thread: the status bar and
                    # log would go on claiming "Watching ..." forever with
                    # nothing actually happening again, and no error would
                    # ever be shown. Log it and keep watching instead.
                    self._log("ERROR during watch-folder scan (will retry next check):\n"
                              + traceback.format_exc())

                self.next_scan_at = time.time() + interval_min * 60
                waited = 0.0
                while (waited < interval_min * 60 and not self.watch_stop_event.is_set()
                       and not self.watch_trigger_now_event.is_set()):
                    time.sleep(1.0)
                    waited += 1.0
        finally:
            self.next_scan_at = None
            with inflight_lock:
                n_inflight = len(inflight)
            if n_inflight:
                self._log(f"Waiting for {n_inflight} in-progress conversion(s) to stop/finish ...")
            executor.shutdown(wait=True)
            tracking_executor.shutdown(wait=True)
            sys.stdout, sys.stderr = old_stdout, old_stderr
            with self._convert_progress_lock:
                self._convert_progress_tasks.clear()
            self.after(0, self._update_convert_progress_ui)

    @staticmethod
    def _path_fingerprint(path):
        """(total_size, latest_mtime) for a file, or recursively for every
        file under a folder -- used as the "has this stopped changing yet"
        signal for both a single growing file and a Luxendo dataset folder
        that's still acquiring new timepoints."""
        if path.is_file():
            st = path.stat()
            return st.st_size, st.st_mtime
        total_size = 0
        latest_mtime = 0.0
        for p in path.rglob("*"):
            if p.is_file():
                try:
                    st = p.stat()
                except OSError:
                    continue
                total_size += st.st_size
                latest_mtime = max(latest_mtime, st.st_mtime)
        return total_size, latest_mtime

    def _scan_and_process(self, folder, kwargs, quiet_period, executor, inflight, inflight_lock,
                           tracking_executor, mastodon_settings, tracking_inflight,
                           tracking_inflight_lock):
        # Files matching the numbered-ND2-series pattern are excluded here --
        # each one is only ever a single timepoint, not a complete dataset on
        # its own, so treating them as flat one-shot candidates would produce
        # a separate broken, single-timepoint output per file. That pattern
        # is only ever handled series-aware, via live-append mode below.
        nd2_series_files = {p for files in core.find_numbered_nd2_series(folder).values()
                             for p in files.values()}
        candidates = sorted(p for pat in INPUT_GLOB_PATTERNS for p in folder.glob(pat)
                             if p not in nd2_series_files)
        candidates += sorted(
            p for p in folder.iterdir()
            if p.is_dir() and (core._looks_like_luxendo_dir(p) or core._LUX_STACK_DIR_RE.match(p.name)
                               or core._looks_like_ome_companion_dir(p)))
        seen_this_scan = set()
        for path in candidates:
            if self.watch_stop_event.is_set():
                return
            seen_this_scan.add(path)
            if path in self.processed_files:
                continue
            with inflight_lock:
                if path in inflight:
                    continue  # already converting from an earlier scan -- don't resubmit
            _, xml_path = core.compute_output_paths(
                path, kwargs.get('output_dir'), kwargs.get('subfolder', True))
            split = core.read_split_manifest(xml_path)
            if xml_path.exists() or (split is not None and split[0]):
                self.processed_files.add(path)   # resaved in an earlier run of this tool
                continue
            try:
                size, mtime = self._path_fingerprint(path)
            except OSError:
                continue  # e.g. vanished mid-scan

            # Safeguard 1: size (recursive, for a folder) must be identical to
            # what we saw on the previous scan -- if the upstream copy/transform
            # step (or, for Luxendo, the acquisition itself) is still writing,
            # size will have changed and we simply wait for the next scan.
            prev_size = self.last_seen_sizes.get(path)
            self.last_seen_sizes[path] = size
            if prev_size is None or prev_size != size:
                self._log(f"{path.name}: size changed since last check (still being written/copied/"
                          f"acquired) -- will re-check next scan")
                continue

            # Safeguard 2: on top of that, require it to also have been untouched
            # for at least `quiet_period` seconds, in case a copy tool pauses
            # between chunks for exactly one scan interval.
            if quiet_period > 0 and time.time() - mtime < quiet_period:
                self._log(f"{path.name}: size is stable but was modified less than "
                          f"{quiet_period:g}s ago -- waiting a bit longer")
                continue

            # Submit and move straight on to the next candidate -- this is what
            # lets a second (third, ...) file start converting immediately
            # once it's stable, rather than waiting for this scan's earlier
            # files to finish. The executor itself (sized to "Max files
            # converting at once") caps how many run at the same time; any
            # extra submissions just queue and start as a slot frees up.
            with inflight_lock:
                inflight.add(path)
            self._log(f"=== New file detected and stable: {path.name} ===")
            executor.submit(self._convert_one_watched_file, path, kwargs, inflight, inflight_lock,
                             tracking_executor, mastodon_settings, tracking_inflight,
                             tracking_inflight_lock)

        # forget size history for files that disappeared from the folder
        for stale_path in list(self.last_seen_sizes):
            if stale_path not in seen_this_scan:
                self.last_seen_sizes.pop(stale_path, None)

    def _submit_tracking(self, tracking_executor, tracking_inflight, tracking_inflight_lock,
                          xml_path, mastodon_settings):
        """Submits a Mastodon tracking pass for xml_path unless one is
        already queued or running for it. Without this guard, a fast scan
        interval could submit a fresh tracking request every single scan
        while an earlier one for the very same target is still working
        through _track_with_mastodon's activity-based wait (see there) --
        piling up several redundant passes that, once they finally get a
        turn, would just re-check the same XML and mostly find nothing new
        left to do. Different targets are NOT serialized against each
        other here -- tracking_executor has enough workers for that (see
        _watch_loop) -- this only ever blocks a target against itself.

        Also checks/holds self._mastodon_active_xml_paths -- shared with
        "Run Mastodon Now" (_run_mastodon_now) -- so the two can never open
        two Fiji instances on the same .mastodon project at once, regardless
        of which one got there first."""

        reason = self._mastodon_pre_launch_reason_to_skip(xml_path, mastodon_settings)
        if reason is not None:
            self._log(f"Mastodon: {xml_path.name} -- {reason}")
            return
        
        key = str(xml_path)
        with tracking_inflight_lock:
            if key in tracking_inflight:
                self._log(f"Mastodon: {xml_path.name} already has a tracking pass queued or "
                          f"running -- not submitting another one yet.")
                return
            tracking_inflight.add(key)
        with self._mastodon_active_xml_paths_lock:
            if key in self._mastodon_active_xml_paths:
                self._log(f"Mastodon: {xml_path.name} already has a tracking pass running "
                          f"(started via \"Run Mastodon Now\") -- not submitting another one yet.")
                with tracking_inflight_lock:
                    tracking_inflight.discard(key)
                return
            self._mastodon_active_xml_paths.add(key)

        def _run():
            try:
                self._track_with_mastodon(xml_path, mastodon_settings)
            finally:
                with tracking_inflight_lock:
                    tracking_inflight.discard(key)
                with self._mastodon_active_xml_paths_lock:
                    self._mastodon_active_xml_paths.discard(key)

        tracking_executor.submit(_run)

    def _convert_one_watched_file(self, path, kwargs, inflight, inflight_lock, tracking_executor,
                                   mastodon_settings, tracking_inflight, tracking_inflight_lock):
        """Runs on one of the watch session's executor threads -- this is the
        per-file body that used to be inline in _scan_and_process. Moved out
        so multiple of these can be in flight at once (see _watch_loop)."""
        try:
            _res = core.convert(path, stop_event=self.watch_stop_event, **kwargs)
            if self.watch_stop_event.is_set():
                # stopped mid-conversion -- the output is incomplete. Remove
                # it so this file gets a full, clean retry the next time
                # watching starts, instead of being mistaken for "already done"
                # just because its XML happens to exist.
                zarr_path, xml_path = core.compute_output_paths(
                    path, kwargs.get('output_dir'), kwargs.get('subfolder', True))
                split = core.read_split_manifest(xml_path)
                for _z, _x in (split[1] if split else [(zarr_path, xml_path)]):
                    shutil.rmtree(_z, ignore_errors=True)
                    _x.unlink(missing_ok=True)
                core.split_manifest_path(xml_path).unlink(missing_ok=True)
                self._log(f"{path.name}: stopped partway through -- removed the "
                          f"partial output so it gets a full retry next time.")
            else:
                self.processed_files.add(path)
                self.last_seen_sizes.pop(path, None)
                self._log(f"=== Finished {path.name} ===")
                # Submitted to the dedicated tracking executor rather than
                # awaited here -- see _watch_loop for why: a slow/hung
                # tracking pass must not hold this conversion's inflight
                # slot open. One submission per output (several when tiles
                # were written as separate datasets).
                for _zp, _xml_path in _res.outputs:
                    self._submit_tracking(tracking_executor, tracking_inflight, tracking_inflight_lock,
                                           _xml_path, mastodon_settings)
        except Exception:
            self._log(f"ERROR converting {path.name}:\n" + traceback.format_exc())
        finally:
            self._finish_convert_progress_thread()
            with inflight_lock:
                inflight.discard(path)

    def _scan_and_process_live_append(self, folder, kwargs, quiet_period, executor, inflight,
                                       inflight_lock, tracking_executor, mastodon_settings,
                                       tracking_inflight, tracking_inflight_lock):
        """Live-append mode: for a Luxendo dataset, or a numbered-ND2-series
        folder (files named Time#####_<series>[_Seq####].nd2 -- see
        Nd2SeriesTarget), that's still being acquired, keep converting new
        timepoints into the same .ome.zarr/.xml as they appear, instead of
        waiting for it to stop growing and instead of ever considering it
        'done'.

        Unlike _scan_and_process (the one-shot mode), a dataset here is never
        added to self.processed_files -- every scan re-checks it and submits
        another core.convert(..., append_mode=True) call, which itself skips
        whatever's already written on disk and only converts genuinely new
        timepoints (see append_mode in core.convert).
        The `inflight` guard matters even more here than in one-shot mode: a
        growing dataset is reconsidered every single scan by design, so
        without it the same dataset could get resubmitted before its previous
        conversion even finished. A plain .czi/.nd2/.tif/.tiff file doesn't
        grow new timepoints in place the same way, so those are left to the
        regular one-shot 'Automatically resave new files' behaviour."""
        candidates = sorted(
            p for p in folder.iterdir()
            if p.is_dir() and (core._looks_like_luxendo_dir(p) or core._LUX_STACK_DIR_RE.match(p.name)
                               or core._looks_like_ome_companion_dir(p)))
        candidates += _find_nd2_series_targets(folder)
        for path in candidates:
            if self.watch_stop_event.is_set():
                return
            with inflight_lock:
                if path in inflight:
                    continue  # still converting from an earlier scan -- don't resubmit yet
            try:
                _size, latest_mtime = _target_fingerprint(path)
            except OSError:
                continue  # e.g. vanished mid-scan

            # Only safeguard against grabbing a timepoint mid-write -- unlike
            # one-shot mode, we deliberately do NOT wait for the whole dataset
            # to stop growing first (append_mode below only reads/writes
            # whatever's new, so there's no need to wait for a final size).
            if quiet_period > 0 and time.time() - latest_mtime < quiet_period:
                self._log(f"{path.name}: still being written to (last change under "
                          f"{quiet_period:g}s ago) -- will check again next scan")
                continue

            with inflight_lock:
                inflight.add(path)
            self._log(f"=== Checking {path.name} for new timepoints (live-append) ===")
            executor.submit(self._convert_one_live_append_file, path, kwargs, inflight,
                             inflight_lock, tracking_executor, mastodon_settings,
                             tracking_inflight, tracking_inflight_lock)

    def _convert_one_live_append_file(self, path, kwargs, inflight, inflight_lock, tracking_executor,
                                       mastodon_settings, tracking_inflight, tracking_inflight_lock):
        """Runs on one of the watch session's executor threads -- the
        per-dataset body that used to be inline in _scan_and_process_live_append.
        `path` is either a real Path or an Nd2SeriesTarget (see _target_convert
        etc. above) -- both work the same from here on."""
        try:
            kw = dict(kwargs)
            kw['append_mode'] = True  # always forced here regardless of the
                                       # manual "Append mode" checkbox's value
            _res = _target_convert(path, stop_event=self.watch_stop_event, **kw)
            if self.watch_stop_event.is_set():
                # Unlike one-shot mode, nothing gets deleted here: append
                # mode never overwrites what's already on disk, so a
                # partial run is simply picked up again (skipping what's
                # already done) next time watching is started.
                self._log(f"{path.name}: stopped partway through -- already-written "
                          f"timepoints are untouched and will resume from there next time.")
            else:
                self._log(f"=== {path.name}: up to date (live-append) ===")
                # See _watch_loop: tracking runs on its own executor so a
                # slow/hung pass can't hold this target's inflight slot open
                # and block it from being rescanned/re-converted next time.
                for _zp, _xml_path in _res.outputs:
                    self._submit_tracking(tracking_executor, tracking_inflight, tracking_inflight_lock,
                                           _xml_path, mastodon_settings)
        except Exception:
            self._log(f"ERROR converting {path.name}:\n" + traceback.format_exc())
        finally:
            self._finish_convert_progress_thread()
            with inflight_lock:
                inflight.discard(path)

    # -------------------------------------------------------------- exit --
    def _on_close(self):
        if self.watch_thread is not None:
            self.watch_stop_event.set()
        self.destroy()


if __name__ == "__main__":
    App().mainloop()
