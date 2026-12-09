# Reproduction guide

Run `sha256sum -c SHA256SUMS.txt` at the package root. Allow a writable work directory for outputs. The included timing data from Suzaku and XRISM are selected photon events and good-time intervals. The XMM-Newton timing inputs are reconstructed locally from the public archives under the [provider terms](LICENSING.md). The complete raw acquisition manifest is `evidence/codex_public/evidence/raw_downloads.json`.

## Timing and Figures 1–2

Use Python with NumPy, SciPy, Astropy and Matplotlib. Tested versions are in `evidence/codex_public/evidence/software.json`.

```bash
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
root="$PWD"
work=/absolute/path/to/work
mkdir -p "$work/results" "$work/figures" "$work/reduced" "$work/historical_inputs"
cd evidence/codex_public
python code/rebuild_xmm_timing.py evidence/xmm_timing_archive_inputs.json "$work"
cp evidence/reduced/*.npz "$work/reduced/"
cp -r historical_inputs/suzaku historical_inputs/xrism "$work/historical_inputs/"
python code/timing_checks.py "$work/reduced" "$work/results/timing.json" --draws 1000
python code/period_likelihood.py "$work/reduced" "$work/results/timing.json" "$work/results/period_likelihood.json"
python code/history_checks.py "$work/historical_inputs" "$work/results/historical_extract_checks.json"
python code/pulse_maps.py "$work/reduced" "$work/results/pulse_maps.json"
cp evidence/iron_line_check.json "$work/results/"
python code/make_figures.py "$work/results" "$work/figures"
```

The reconstruction downloads and verifies 16 XMM-Newton products (about 461 MB compressed) and rebuilds the three primary and seven historical photon tables using the published selections and timing corrections. Checksums apply to the original archive inputs. Reconstructed values may vary at floating-point precision and NPZ bytes can vary by platform. Verify against the retained timing and phase-analysis results.

For fresh extraction of the primary event tables from all three missions use `python code/acquire_inputs.py evidence/raw_downloads.json "$work"` followed by `python code/reduce_archive.py "$work/unpacked" "$work/raw" "$work/reduced"`. Allow approximately 8 GB of scratch space. For the count-space iron check use `python code/iron_line_check.py "$work/raw" "$work/results/iron_line_check.json" --draws 450`. The simulations use the selected-period window. Results outside that window do not follow from these calibrations.

## Response-folded spectroscopy and Figure 3

Prepare HEASoft 6.37.1, PyXspec and AtomDB/APEC 3.1.3. The two AtomDB input names and hashes appear in `evidence/calibrated_spectroscopy/PROVENANCE.csv`. Install them at `data/xspecdata/heasoft/spectral/modelData/` in the spectroscopy working directory. Missing APEC files can produce zero thermal flux.

```bash
cd "$root"
s=evidence/calibrated_spectroscopy
sw="$work/spectroscopy"
mkdir -p "$sw/data/xmm" "$sw/data/xrism/work" "$sw/figures"
cp -r "$s"/{src,results} "$sw/"
cp "$s"/products_xrism/* "$sw/data/xrism/work/"
while IFS=$'\t' read -r file digest url; do
    curl -fLS "$url" -o "$sw/data/xmm/$file" || exit 1
    (cd "$sw/data/xmm" && printf '%s  %s\n' "$digest" "$file" | sha256sum -c -) || exit 1
done < "$s/XMM_INPUTS.tsv"
bash "$sw/src/02_prep_xmm.sh" "$sw/data/xmm"
python "$sw/src/08_figures.py" fek
```

The generated `fig2_FeK_zoom.png` appears as Figure 3 in this release. Use `03_fit.py` with dataset `xmm2018`, `xmm0304` or `xrism` to refit. Use `05_phase_xmm.py` with the reconstructed screened 2018 photon table (`$work/historical_inputs/xmm/photons_0830450101_screened.npz`), group phase spectra with `ftgrouppha` and pass them to `06_phasefit_xmm.py`. The response archives and CALDB dependencies for full Xtend extraction are listed in `PROVENANCE.csv`. Publication copies of four response products have local FITS history paths removed. Release checksums record their resulting bytes.

## XMM pipeline peak

Download the files listed in `evidence/pipeline_product_check/downloaded_products_sha256.txt` and verify the hashes. The `s3/` and `ftp/` paths are relative to the same observation directory at the [HEASARC S3 mirror](https://nasa-heasarc.s3.amazonaws.com/?list-type=2&prefix=xmm%2Fdata%2Frev0%2F0830450101%2FPPS%2F&max-keys=1000) and [HEASARC HTTPS archive](https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/0830450101/PPS/). The 2019 and 2024 processings number this source 20 and 15 respectively. Confirm header position and run `pps_header_and_power_check.py` with the download directory.
