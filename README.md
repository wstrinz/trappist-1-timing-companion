# Verified timing bounds for a TRAPPIST-1 relative periodic orbit

Replay companion v1.0.0 · Will Strinz · [ORCID](https://orcid.org/0009-0007-7682-8284)

Read [the paper](paper/trappist-timing.pdf), especially §10. The exclusion is conditional on continuous integration premises. It concerns the specified E36-connected family and a small spatial neighborhood. The historical finite arc has different calibration and uncertainty rules. HST supplies a diagnostic only. No claim identifies the observed system or proves its stability.

## Prepare the timing input

The reader supplies [Ducrot et al., Table 13](https://arxiv.org/html/2006.13826v1#A1.T13). Its timing compilation is excluded. Work from the extracted root, with a short path and a clean Python 3.10 or 3.11 virtual environment. Use a location outside this directory for the local data and do not commit or upload them. With permission to retrieve and use the article, run

```sh
python -B prepare_spitzer.py --fetch --out ../spitzer.json
```

Only this optional command fetches HTML. Alternatively use one of the following local inputs. Each command requires an unused output path.

```sh
python -B prepare_spitzer.py --html ../ducrot.html --out ../spitzer.json
python -B prepare_spitzer.py --csv ../table13.csv --out ../spitzer.json
```

Use the original arXiv HTML, not a saved rendering. For UTF-8 CSV use the header `planet,epoch,midtime,quoted_error`. Transcribe all 159 rows including the two later exclusions. Use the lowercase planet letter, integer epoch and exactly the two printed decimal strings including trailing zeros. Times are BJD TDB minus 2450000 in days and errors are in days. Omit depths and channel identifiers. An existing authorized JSON matching the canonical digest can be used directly.

The historical HTML SHA-256 is `b71c2bd1b726ee371876f331c32d418fc8825daf990328314129f1c69cd619bb`. HTML formatting may change. A raw mismatch is disclosed. Every path requires the same canonical JSON SHA-256 `38c1bf9922a0437c2b3439035f9cdf06851b0d0818347cffd7a2b4f270fff71c`. Stop if it fails. Do not change pins. See [provenance](PROVENANCE.md) for the filter and [attribution](NOTICE.md) for sources.

## Offline replay

```sh
python -m pip install -r requirements.txt
python -B verify.py --all --spitzer ../spitzer.json
```

After dependency installation no network access is needed. Use one core, keep assertions enabled and allow at least 1 GB of temporary disk space. The checker copies only manifested files plus the verified timing input to disposable storage. Without local timing data, `python -B verify.py` checks listed file hashes and `python -B verify.py --assembly` checks upstream assembly. Neither verifies the timing results. To run only the timing stage use `python -B verify.py --proof --spitzer ../spitzer.json`.

1. Assembly unpacks the four records ZIPs, checks their member hashes, moves aside the archived result and rebuilds the eight-interval range certificate. The expected LF SHA-256 is `b24ffcde6bfff2e3e9c1994adcf59cc3e11c67b3d0dc47a8dce32a9c42102a5d`.
2. The proof stage checks signed stream identities, HST checkpoints and the Gaussian diagnostic. The scripts in nine/ check the historical finite-arc supports, nine-date alias cover, controls and rejection of a corrupted dual. rc2/verify_repeat.py checks the final thresholds, subset classification and 159-date witnesses. rc2/verify_arc.py checks the separate 161-date bounds and 483 event brackets. Expect “PASS conditional proof replay”.

See [NATIVE.md](NATIVE.md) before interpreting a pass. No fresh integration is implied. The historical binary control is assumed. The merit of the interval premises cannot be inferred from endpoint data or a digest. Some archived technical notes and modules describe broader experiments with omitted inputs. Only the commands above constitute the supported replay. This package cannot repeat the original photometric reductions, historical fitting campaign or prospective tests.

The paper and HST supplement form one pdfLaTeX source under paper/. Compile twice with shell escape disabled. Cite this work and the [earlier linear dependency](https://doi.org/10.5281/zenodo.25130869) separately.

## Mission acknowledgements

The [Ducrot et al. timing study](https://doi.org/10.1051/0004-6361/201937392) used NASA's Spitzer Space Telescope, operated by the Jet Propulsion Laboratory, California Institute of Technology, under contract with NASA. The Hubble cadence analysis (NASA/ESA program 15304) and James Webb photometry checks (NASA/ESA/CSA programs 1981, 6456 and 9256) used products from the Mikulski Archive for Space Telescopes at the Space Telescope Science Institute. The Association of Universities for Research in Astronomy operates the institute under NASA contracts NAS5-26555 for Hubble and NAS5-03127 for Webb.

See [source credits and terms](NOTICE.md), [MAST mission guidance](https://stdatu.stsci.edu/publishing/mission-acknowledgements) and [Spitzer acknowledgement guidance](https://irsa.ipac.caltech.edu/data/SPITZER/docs/spitzermission/publications/ackn/). Mission credit does not imply financial support. The article uses published timing estimates for the historical comparisons.
