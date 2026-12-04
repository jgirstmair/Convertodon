# OME-Zarr Converter + Auto-Tracking with Mastodon

Converts Zeiss CZI, Nikon ND2, TIFF, or Luxendo raw HDF5 datasets into OME-Zarr with a matching BigStitcher/BigDataViewer XML, so large multi-tile, multi-channel, multi-timepoint data can be opened and stitched in Fiji without loading everything into RAM. Optionally, new timepoints are tracked in Mastodon on the fly.

Keep these three files in the same folder:

1. [Convertodon_gui.py](https://gitlab.mn.tu-dresden.de/pol-microscopy-image-analysis/ome-zarrconverter-mastodon-auto-tracker/-/raw/main/Convertodon_gui.py?ref_type=heads&inline=false): Tkinter GUI
2. [omezarr_converter.py](https://gitlab.mn.tu-dresden.de/pol-microscopy-image-analysis/ome-zarrconverter-mastodon-auto-tracker/-/raw/main/omezarr_converter.py?ref_type=heads&inline=false): conversion engine, longest-track crop, command-line interface
3. [mastodon_tracker.py](https://gitlab.mn.tu-dresden.de/pol-microscopy-image-analysis/ome-zarrconverter-mastodon-auto-tracker/-/raw/main/mastodon_tracker.py?ref_type=heads&inline=false): Fiji/Jython tracking script (only needed for tracking)

[Recommended Fiji](https://doi.org/10.5281/zenodo.24560438) (up to date and tested)
<img width="4436" height="736" alt="convertodon_logo" src="https://github.com/user-attachments/assets/140843b4-3076-4bca-aa2f-4728b57b1dab" />




---

## Features

**Input**
- CZI, ND2 and TIFF are read with automatic T/C/Z/tile, calibration and channel-name detection (manual override available).
- Zeiss mosaic (`M`) and scene (`S`) tiling are both supported; tile positions come from pixel-accurate subblock bounding boxes.
- Luxendo (TruLive3D / InVi SPIM / MuVi SPIM): point it at the session folder or its `raw` subfolder. Stage position and pixel size come from each timepoint's JSON.
- Numbered-ND2-series folders (one `.nd2` per position and timepoint, e.g. `Time00000_PointA_Seq0000.nd2`) are split into one growing dataset per series. See `--nd2-series` or the "?" next to "Add Folder...".
- Optional X/Y/Z cropping and timepoint selection (`0-9`, `0-20:2`, `0-4,10,20-24`), global or per file.
- Optional XY downsampling (2x/4x/6x/8x or custom, fractional needs `scipy`); pixel size in the XML is scaled to match.
- Optional **isotropic resampling** (`--isotropic`): resamples Z to match the final X/Y pixel size. Needs `scipy`.

**Watch Folder / live data**
- Watch Folder converts new files automatically, with a configurable interval and a quiet-period safeguard against files still being written.
- **Live-append** keeps adding new timepoints to the same `.ome.zarr`/`.xml` for datasets that grow in place (Luxendo, numbered ND2 series). A folder with several ND2 series is watched as independent datasets.
- For ND2 series, an optional completion-marker check (on by default) requires a `{t:05d}.txt` file in the parent folder before a timepoint counts as finished. Switch it off if your software doesn't write markers.
- Re-running a Luxendo folder or ND2 series only adds what's new; a single file is fully redone.

**Conversion**
- Writes OME-NGFF v0.4 with configurable pyramid, chunking and compression (zstd default).
- Sequential or parallel writing; several files can convert at once, with a combined progress bar.
- Unreadable views are skipped and recorded as missing in the XML; a setup that fails on every timepoint is dropped.
- The XML is rewritten after each finished timepoint, so the dataset can be opened in BigStitcher during conversion.
- Conversion can be stopped cleanly, leaving a valid partial zarr + XML.
- **XML-only mode** rebuilds the XML from an existing `.ome.zarr` in seconds, without touching pixel data.
- **Mirrored-camera correction** flips and re-aligns a channel or tile in an existing XML, for dual-camera setups where one camera is mirrored. It is safe to re-run. GUI: "Flip tiles or channels in an existing XML" (Advanced tab). CLI: `--modify-xml` with `--flip-channel` or `--flip-tile`, optionally `--output-xml`.

**Automatic Mastodon tracking**

After each conversion pass, Fiji can be launched to track whatever is new via `mastodon_tracker.py`:

- Advanced DoG detector + LAP linker, with the usual parameters exposed. Detector, linker and crop settings are remembered independently, plus one checkbox for the rest of the tab.
- **Incremental**: only newly completed timepoints are detected and linked onto the previous ones, so tracks continue. "Re-track timepoints already done" discards the project and starts over.
- Only the `.mastodon` project is written by default; CSV export, text log and JSON params file are opt-in.
- The CSV stays in sync: column layout is fixed by its header, and it is rewritten automatically if the project was edited elsewhere (e.g. manual track fixes in Mastodon). "Regenerate CSV" does this on demand.
- **Interpolate missing spots** fills straight-line X/Y/Z for gap-closed timepoints in the CSV only (flagged in their own column).
- **Longest-track crop**: crops a fixed-size box around the longest track for every timepoint. Options: XY/Z box size (or full Z), one/several/all channels (separate or combined), optional MIP and MIP-of-MIPs, one file per track or per timepoint, and handling of tied tracks. Output goes to a `Results` folder next to the project.
- Optional cap on tracked timepoints ("stop tracking after N").
- **Run Mastodon Now** triggers one pass on a chosen `.xml` or all ticked queue files (optionally in parallel). **Stop Tracking** kills a slow pass without affecting conversion.
- Requires Fiji with the Mastodon and BigStitcher update sites. "Run Fiji in the background" exists in code but is disabled in the GUI as unreliable.

**GUI**
- Tabs: Input/Output, Calibration & ROI, Watch Folder, Mastodon Tracking, Advanced. Every setting has a "?" help button.
- Metadata reading runs in the background; per-file overrides for pixel size and timepoints.
- Color-coded log panel (errors orange, warnings amber, success green, help crimson); no popups.
- Conversion and crop progress bars; Stop button relabels itself by mode.

**Command line**

Everything in the conversion is available via `omezarr_converter.py --help` (`--pixel-size`, `--timepoints`, `--x/y/z-range`, `--workers`, `--xml-only`, `--no-subfolder`, `--nd2-series`, `--nd2-no-completion-marker`, `--downsample-xy`, `--isotropic`, `--append`, `--modify-xml`, etc.). Tracking and longest-track crop are GUI-only.

---

## Setup (Windows)

1. **Install Miniconda** from https://docs.conda.io/en/latest/miniconda.html. Accept the Anaconda terms of service if prompted (`conda tos accept ...`).
2. **Create the environment:**
   ```bat
   conda create -n convertodon python=3.11 -y
   conda activate convertodon
   ```
3. **Install packages:**
   ```bat
   pip install aicspylibczi tifffile "zarr>=3" numcodecs numpy nd2
   ```
   With Miniforge instead:
   ```bat
   conda install -c conda-forge tifffile h5py "zarr>=3" numcodecs numpy nd2
   pip install aicspylibczi
   ```
   Optional: `pip install scipy` for fractional downsampling and isotropic resampling. Tkinter ships with Python on Windows.
4. **Copy the three scripts** into one folder.
5. **(Optional) launcher `.bat`:**
   ```bat
   @echo off
   call C:\ProgramData\miniconda3\Scripts\activate.bat convertodon
   python "PATH\TO\Convertodon_gui.py"
   pause
   ```
6. **Fiji**: to view/stitch results or use tracking, install Fiji with the BigStitcher and Mastodon update sites (separate from the Python setup).

**Run:**
```bat
conda activate convertodon
python Convertodon_gui.py
```
or headless:
```bat
python omezarr_converter.py input.czi --pixel-size 0.145 0.145 0.145 --workers 8
```
