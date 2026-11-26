# CZI/TIFF/ND2/LUX.H5 → OME-Zarr + BigStitcher Converter + Auto-Tracking with Mastodon

Converts Zeiss CZI (including Lattice Lightsheet LLS7), Nikon ND2, TIFF, or
Luxendo raw HDF5 datasets into OME-Zarr with a matching BigStitcher/
BigDataViewer XML, so large multi-tile, multi-channel, multi-timepoint
datasets can be opened and stitched in Fiji without needing everything
loaded into RAM at once -- and optionally kept automatically tracked in
Mastodon as new timepoints arrive, with per-track cropped output generated
alongside it.

Three files, same folder:

1. [Convertodon_gui.py](https://gitlab.mn.tu-dresden.de/pol-microscopy-image-analysis/ome-zarrconverter-mastodon-auto-tracker/-/raw/main/Convertodon_gui.py?ref_type=heads&inline=false) — Tkinter GUI front-end (imports the core script directly)
2. [omezarr_converter.py](https://gitlab.mn.tu-dresden.de/pol-microscopy-image-analysis/ome-zarrconverter-mastodon-auto-tracker/-/raw/main/omezarr_converter.py?ref_type=heads&inline=false) — core conversion logic, longest-track crop extraction, and command-line interface
3. [mastodon_tracker.py](https://gitlab.mn.tu-dresden.de/pol-microscopy-image-analysis/ome-zarrconverter-mastodon-auto-tracker/-/raw/main/mastodon_tracker.py?ref_type=heads&inline=false) — Fiji/Jython script for automatic Mastodon tracking (required if you use that feature; otherwise conversion works fine without it)
  

- [Recommended Fiji ](https://datashare.tu-dresden.de/s/reTJNXw2XRTZ8Xk) (up to date and tested)
---

## What it can do

**Input handling**
- Reads CZI (via `aicspylibczi`), ND2 (via `nd2`), and TIFF (via `tifffile`),
  auto-detecting T/C/Z/tile dimensions, pixel/voxel calibration, and channel
  names from metadata (with manual override options if metadata is missing
  or wrong).
- Handles both ways Zeiss files represent multiple tiles: true mosaic (`M`
  dimension) and scene-based tiling (`S` dimension) — both are treated as
  separate BigStitcher tiles/views.
- ND2: reads T/C/Z/P (xy stage position) dimensions; tile stage coordinates
  come from the file's XYPosLoop experiment metadata when present.
- Luxendo (TruLive3D / InVi SPIM / MuVi SPIM) raw HDF5: point it at the
  session folder (or its `raw` subfolder). Tile/stage position and pixel
  size are read from each timepoint's own JSON metadata, reproducing the
  same physical placement as Luxendo's own BDV export; per-tile Z depth is
  read from the actual HDF5 array rather than assumed constant.
- Numbered-ND2-series folders: some acquisition setups write one `.nd2` file
  per (position, timepoint) instead of one growing file with an internal T
  axis — e.g. `Time00000_PointA_Seq0000.nd2`, `Time00001_PointA_Seq0004.nd2`,
  .... Files are grouped by the `<series>` part of the name (the optional
  `_Seq####` suffix is ignored — it's just a running counter) into separate
  growing datasets, each with its own `.ome.zarr`/`.xml`. A folder can hold
  several series (positions) at once. See `--nd2-series` for the CLI, or the
  "?" next to "Add Folder..." in the GUI, for the exact naming rules.
- Tile positions are read from pixel-accurate bounding boxes straight from
  the subblock data (not fragile XML stage-position parsing), so tiles open
  in BigStitcher already roughly on-grid instead of stacked at the origin.
- Optional spatial ROI cropping (X/Y/Z ranges) and timepoint subset selection
  (e.g. `0-9`, `0-20:2`, `0-4,10,20-24`), globally or per file.
- Optional XY downsampling during conversion (2x/4x/6x/8x, or a custom
  factor including fractional, e.g. 6.25x) — Z is left untouched, and the
  pixel size written to the XML is scaled to match, so physical calibration
  stays correct. Whole-number factors need no extra package; fractional
  factors need `scipy`.
- Optional **isotropic resampling** (`--isotropic` / "Make isotropic" in the
  GUI): resamples Z so the written voxel is cubic, matching the final X/Y
  pixel size (i.e. after XY downsampling, if any). Combines with XY
  downsampling — e.g. 2x downsampling + isotropic halves X/Y resolution
  first, then resamples Z to match that coarser spacing. Needs `scipy`.

**Growing / live datasets**
- **Watch Folder** mode picks up new files/datasets dropped into a folder
  automatically, on a configurable interval, with a "quiet period" safeguard
  against touching something still being written or copied.
- **Live-append mode** (a Watch Folder option) is for datasets that keep
  growing in place — a Luxendo acquisition or a numbered-ND2-series folder
  that's still being acquired. Instead of waiting for the dataset to finish
  and converting it once, it keeps adding new timepoints to the *same*
  `.ome.zarr`/`.xml` as they appear, indefinitely, at the configured check
  interval. A folder with several ND2 series in it is watched as that many
  independent growing datasets.
- For numbered-ND2-series folders specifically, an optional **completion-
  marker** check (on by default) requires a matching `{t:05d}.txt` file in
  the parent of the watched folder before a timepoint counts as available —
  some acquisition tools pre-allocate each `.nd2` file at its final size
  immediately, so file existence/size alone isn't a reliable "this
  timepoint is actually finished" signal. Can be switched off if your
  acquisition software doesn't write these markers.
- Re-running conversion on a Luxendo folder or an ND2-series entry (from the
  manual queue, not just Watch Folder) automatically only adds what's new —
  already-written timepoints are never re-read or re-written. A plain single
  file still fully redoes each time, since "convert this again" means "redo
  it" there, not "resume it".

**Conversion**
- Writes OME-NGFF v0.4 zarr with a configurable multiresolution pyramid,
  chunking, and compression (zstd by default).
- Sequential or parallel (multiple worker processes) writing — parallel gives
  close to linear speedup across CPU cores for datasets with many
  tile/channel/timepoint combinations. Several files can also convert at
  once (in parallel, each with its own share of worker processes), with a
  live **conversion progress bar** (bottom of the GUI, always visible
  regardless of which tab is open) showing combined progress across
  everything currently converting.
- **Resilient to read failures**: if a specific view can't be read (e.g. a
  corrupted or genuinely missing subblock in the source file), that one view
  is skipped and recorded as a "missing view" in the XML — the rest of the
  conversion continues rather than aborting. A setup (tile/channel
  combination) that fails on *every* timepoint is dropped from the XML
  entirely, since BigStitcher's OME-Zarr loader can't open a file at all if
  any declared setup has zero real data.
- **Live progress**: the XML is rewritten after each timepoint fully
  finishes, so the dataset can already be opened in BigDataViewer/BigStitcher
  *while a long conversion is still running* — you'll just see fewer
  timepoints until they're done.
- **Stoppable**: a running conversion can be interrupted cleanly — views
  already in progress finish normally, anything not yet started is cancelled,
  and you're left with a valid (if partial) zarr + XML rather than a
  half-written mess.
- **XML-only mode**: rebuild the XML from an existing `.ome.zarr` without
  re-reading or re-writing any pixel data — useful after an interrupted run,
  or if the XML gets lost/deleted, since it just scans what's actually on
  disk (takes seconds regardless of dataset size).
- **Mirrored-camera correction**: for dual-camera setups where one camera's
  image comes out horizontally mirrored relative to the other (e.g. two
  optical paths off a beamsplitter with a different number of fold mirrors)
  even though both cameras see the same field of view, a channel or tile can
  be flagged to be mirrored and re-aligned on top of its reference
  (non-flipped) counterpart, instead of trusting wherever its own metadata
  places it. This edits an existing BigStitcher XML directly — no source
  data is re-read or re-written — and is safe to re-run: it replaces rather
  than duplicates any flip/translation entries from an earlier pass on the
  same target(s). In the GUI: "Flip tiles or channels in an existing XML"
  (Advanced tab). On the CLI: `--modify-xml` (plus `--flip-channel` or
  `--flip-tile`, mutually exclusive with each other) and optionally
  `--output-xml` to write elsewhere instead of overwriting in place.

**Automatic tracking with Mastodon**
After each conversion pass — one-shot, or one increment of a live-append
watch — the tool can optionally launch Fiji and run
[Mastodon](https://mastodon.readthedocs.io/) tracking on whatever's new,
via `mastodon_tracker.py`:

- Uses Mastodon's Advanced DoG detector + LAP Linker, with the usual
  parameters exposed (diameter, quality threshold, detect bright/dark
  blobs, add behavior; linking distance, gap-closing, track splitting/
  merging). Detector, linker, and longest-track crop settings can each be
  "remembered" across sessions independently of each other; one further
  "Remember" checkbox covers the whole top section of the tab at once
  (enable, compute features, interpolate gaps, CSV/log/params-JSON output,
  Fiji executable path, and the timepoint limit) so there's a single
  checkbox to keep track of there instead of several.
- **Incremental, not repeated**: only newly-completed timepoints are
  detected and linked, bridged onto the previously-tracked timepoint's
  spots, so tracks continue instead of restarting. Safe to trigger
  repeatedly on a growing dataset. An explicit **"Re-track timepoints
  already done"** option is available for the (destructive — it discards
  the existing project and starts over) case where you actually want a
  full clean redo, e.g. after changing detector/linker settings.
- **Minimal footprint by default**: only the `.mastodon` project itself is
  ever written. A CSV spot export, a per-run text log, and the JSON
  handoff file used internally are all opt-in.
- **CSV export** stays correct across changes that happen outside a normal
  tracking pass: its column layout is locked in from the file's own header
  so a later pass with more Mastodon features registered can never silently
  shift older rows out of alignment, and if the `.mastodon` project itself
  changes without a matching tracking pass following it — most notably,
  fixing a track by hand directly in Mastodon's own GUI — the CSV is
  automatically rewritten from the project's current state the next time
  anything runs against that file. A **"Regenerate CSV"** button (next to
  "Run Mastodon Now") triggers that resync on demand, for a single file or
  every ticked file in the queue, honoring "Compute features after
  tracking" and "Interpolate missing spots" exactly like a normal pass
  would, without attempting any detection/linking.
- **"Interpolate missing spots"**: when gap-closing bridges a track across
  timepoints with no detected spot, this fills in straight-line interpolated
  X/Y/Z for the missing timepoints in the exported CSV (position only,
  matching Fiji's own "Interpolate missing spots" command in spirit, but
  only ever touching the CSV — never the `.mastodon` project itself).
  Interpolated rows are flagged in their own CSV column so they're easy to
  tell apart from real detections.
- **Longest-track crop**: once a track is followed across a dataset, a
  fixed-size box centered on it can be automatically cropped out for every
  timepoint — useful for closer inspection or downstream analysis of one
  object without the rest of the field of view. Configurable box size in
  XY and Z independently (or "auto" for the full native Z range); can crop
  one channel, several, or every channel, either as separate files or
  combined into a single multi-channel file; an additional maximum-
  intensity-projection output (and, on top of that, a further "MIP of the
  MIPs" collapsing time too, for an at-a-glance summary of everywhere a
  moving object swept through over the whole recording) can be written
  alongside the full volume; output can be one file per track or split into
  one file per timepoint (landing in a per-track subfolder, named by the
  original dataset's timepoint number so gaps stay traceable). When more
  than one track ties for "longest", either a deterministic single pick or
  every tied track (optionally capped at a maximum count) can be cropped.
  All crop output lands in a `Results` subfolder next to the `.mastodon`
  project. Reads run in parallel (shared across every channel/track being
  cropped at once, not just within one), with a live progress bar on the
  tab showing combined progress across everything currently cropping.
- Optional cap ("stop tracking after N timepoints") so tracking doesn't
  keep running indefinitely on a very long acquisition; conversion itself
  is unaffected once the cap is hit.
- **"Run Mastodon Now"** triggers one tracking pass directly, without
  waiting for a conversion to finish it automatically — on a single
  `.xml` you point it at, or on every ticked file in the input queue whose
  output already exists, optionally several at once ("Max parallel").
- A dedicated **Stop Tracking** button/mechanism lets a slow or hung
  tracking pass (including an in-progress "Run Mastodon Now" batch) be
  killed without touching an in-progress conversion — tracking can never
  block the Convert or Start-watching button.
- "Run Fiji in the background" (a hidden-desktop mode to avoid Fiji's
  window flashing on screen for every pass) currently exists in the code
  but is disabled in the GUI — it turned out to be unreliable in practice
  (occasional startup failures, and a lingering process that could hold a
  lock on the dataset) and needs further work before it's safe to offer
  again.
- Requires Fiji with the Mastodon (and BigStitcher, to read the
  `.ome.zarr`) update sites enabled; the Fiji executable path is configured
  once in the GUI (covered by the section-wide "Remember" checkbox above)
  or passed to the underlying script directly.

**GUI**
- Single-file conversion, or watch-folder mode that automatically picks up
  and converts new files dropped into a folder (with a "quiet period"
  safeguard so it doesn't touch a file that's still being written/copied).
- Dedicated, explicit "Read Metadata" buttons — metadata detection runs on a
  background thread so it never freezes the interface, even on a large file
  over a slow network path.
- Tabs for Input/Output, Calibration & ROI, Watch Folder, Mastodon Tracking,
  and Advanced settings (pyramid levels, chunk size, compressor, parallel
  workers, XML-only mode, TIFF-specific overrides) — every setting has a
  "?" button with an inline explanation next to it.
- Per-file overrides (from the Input/Output queue) for both pixel size and
  which timepoints to resave, layered on top of the shared/global settings.
- Numbered-ND2-series folders are split into their separate series
  automatically by "Add Folder..." and by Watch Folder, each tracked and
  converted independently.
- Live log panel showing progress, warnings, and errors as they happen. The
  console color-codes output automatically: errors in dark orange, warnings
  in amber, success/completion messages in dark green, and "?" help text in
  crimson (prefixed `HELP >`, with a separator line) — no popup dialogs to
  close.
- A conversion progress bar (bottom of the window, always visible) and a
  longest-track-crop progress bar (on the Mastodon tab) each show combined
  progress across everything currently running, not just one file/crop at
  a time.
- Settings persistence ("Remember" checkboxes), stored per-user, for the
  detector settings, the linker settings, and the longest-track crop
  settings independently, plus one further checkbox covering the rest of
  the Mastodon tab (enable, compute features, interpolate gaps, output
  flags, Fiji executable path, timepoint limit) as a single bundle.
- Calibration & ROI and Mastodon Tracking tabs scroll vertically, so a
  smaller window still shows every setting.
- Stop button (relabels itself "Stop Converting" / "Stop watching" depending
  on mode), plus a separate Stop Tracking button for Mastodon.

**Command line**
Everything the GUI does is also available as CLI flags on
`omezarr_converter.py` — run it with `--help` for the full list
(`--pixel-size`, `--timepoints`, `--x/y/z-range`, `--workers`, `--xml-only`,
`--no-subfolder`, `--nd2-series`, `--nd2-no-completion-marker`,
`--downsample-xy`, `--isotropic`, `--append`, `--modify-xml`/
`--flip-channel`/`--flip-tile`/`--output-xml`, etc.). The longest-track crop and Mastodon tracking
itself are GUI/Fiji-script features, not currently exposed as their own CLI
flags on the core conversion script.

---

## Setting up on a fresh computer (Windows)

### 1. Install Miniconda
Download and install from https://docs.conda.io/en/latest/miniconda.html
(default options are fine). On first use of `conda` in a new environment, you
may be prompted to accept Anthropic's — sorry, **Anaconda's** — terms of
service a few times (`conda tos accept ...`); just follow the prompts.

### 2. Create the environment
Open an Anaconda Prompt (or regular terminal with conda initialized) and run:

```bat
conda create -n bigstitcher python=3.11 -y
conda activate bigstitcher
```

### 3. Install the required packages

```bat
pip install aicspylibczi tifffile "zarr>=3" numcodecs numpy nd2 
```

Optional, only if you use these specific features:
- `pip install scipy` — for a custom, non-whole-number XY downsampling
  factor (e.g. 6.25x). Whole-number factors (2x/4x/6x/8x) don't need it.
- `pip install pywin32` — needed for the "run Fiji in the background" code
  path to be available at all; that option is currently disabled in the
  GUI regardless (see above), so this isn't needed for anything the GUI
  currently offers.

#### Or the following in case Miniforge is installed.

```bat
conda install -c conda-forge tifffile h5py "zarr>=3" numcodecs numpy nd2
pip install aicspylibczi
```
That's the complete list — no other dependencies needed for the converter,
longest-track crop, or GUI itself (the GUI uses Tkinter, which ships with
standard Python on Windows).

### 4. Copy the scripts
Copy `omezarr_converter.py`, `Convertodon_gui.py`, and (if
you'll use automatic Mastodon tracking) `mastodon_tracker.py` into
the same folder on the new machine (path doesn't matter, just keep them
together).

### 5. (Optional) Create a launcher

For double-click convenience, a small `.bat` file avoids having to manually
activate the conda environment every time. Adjust the paths for the new
machine:

```bat
@echo off
call C:\ProgramData\miniconda3\Scripts\activate.bat bigstitcher
python "PATH\TO\Convertodon_gui.py"
pause
```

### 6. Fiji / BigStitcher / Mastodon (separate install)
This tool only *produces* the OME-Zarr + XML (and, optionally, drives
Mastodon tracking and the longest-track crop) — to actually open, view, and
stitch the result, or to use automatic tracking, you still need Fiji with
the BigStitcher and Mastodon plugins installed on the new machine, same as
on the HIVE workstation. That's a normal Fiji update-site install, unrelated
to the Python/conda setup above.

### Running it
```bat
conda activate bigstitcher
python Convertodon_gui.py
```
or headless via the CLI:
```bat
conda activate bigstitcher
python omezarr_converter.py input.czi --pixel-size 0.145 0.145 0.145 --workers 8
```
