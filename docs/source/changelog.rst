Changelog
=========

Version 0.7.2 (2026-12-07)
--------------------------

**Performance:**

* ``pyfrag.py extract`` is roughly 50% faster while results are unchanged. The speedup comes from multi-threaded BAM decompression, a leaner per-read loop, faster fragment construction, and pausing Python's cyclic garbage collector while reading the BAM file.

**New Features:**

* ``pyfrag.py extract --threads``: number of threads used to decompress each BAM file. Defaults to up to 4 for a single BAM file and 1 per file with ``--bam-dir``, so total CPU usage of a single-file run rises slightly. ``Fragment.from_bam``, ``from_bams`` and ``bams_to_frags`` take a matching ``threads`` argument (default 1); with more than one thread, the batch functions start correspondingly fewer worker processes.

Version 0.7.1 (2026-12-07)
--------------------------

**New Features:**

* ``pyfrag.py extract --require-proper-pair`` (opt-in, default off): ignore paired-end reads without the SAM proper-pair flag (``0x2``), to compare results with tools such as FinaleToolkit that filter on it. See :doc:`cli/extract` for why ``pyfraglib`` does not use the flag by default; default extraction output is unchanged.

**Documentation:**

* Added a tutorial based on a simulated dataset

Version 0.7.0 (2026-12-03)
--------------------------

**New Features:**

* GMM fitting of fragment lengths accepts an optional ``seed`` (integer ≥ 0) in the JSON config, which makes the random subsample of fragment lengths reproducible. Without a seed, subsampling behaves as before.

**Breaking Changes:**

* :func:`pyfraglib.math.read_gmm_config` now returns five values (the seed is appended), so code that unpacks its result must be updated

Version 0.6.5 (2026-11-16)
--------------------------

**New Features:**

* ``pyfrag.py extract --skip-supplementary``: ignore secondary and supplementary alignments so that every molecule yields at most one fragment (recommended for long-read data)

**Bug Fixes:**

* Single-end (``--nanopore``) mode: end motifs now come from aligned bases only (soft-clipped adapter/barcode sequence is ignored), and only the end where sequencing starts is trusted (5' for forward, 3' for reverse reads). The other end is stored as ``NNNN`` and skipped when counting end motifs.

**Documentation:**

* Documentation is now hosted on Read the Docs

Version 0.6.3 (2026-07-23)
--------------------------

* Updated installation instructions now that ``pyfraglib`` is available on PyPI

Version 0.6.1 (2026-06-03)
--------------------------

**New Features:**

* ``pyfrag.py extract --min-mapq`` and ``--max-insert-size`` make the extraction thresholds configurable. Defaults (20 and 900 bp) are unchanged.
* Nextflow pipeline reports extraction speed and compression ratio

Version 0.6.0 (2026-04-23)
--------------------------

**Breaking Changes:**

* ``.frag`` files are now stored as Apache Parquet (via ``pyarrow``) instead of gzip-compressed pickle. Files written by earlier versions cannot be read and must be re-extracted from the BAM files.

**New Features:**

* ``pyfrag.py scores`` adds a smoothed WPS column (``wps_smooth``: coverage-normalised, detrended and Savitzky-Golay-smoothed for comparisons between samples), per-region WPS metrics (``wps_metrics_<sample>.csv``: peaks, peak spacing, prominence, 170 bp spectral power), cohort-level WPS summaries in ``global_sample_metrics.csv``, and a WPS spectrum diagnostic plot
* New script ``differential_wps.py`` for differential WPS analysis between two groups of samples
* ``nmf_fragment_lengths.py --signatures``: project samples onto signatures from a previous run instead of refitting

**Bug Fixes:**

* ``nmf_fragment_lengths.py``: fixed a scaling bug that distorted signature mixture fractions
* Nextflow pipeline: the stats process now outputs its ``.csv`` files

Version 0.5.2 (2026-03-11)
--------------------------

**Breaking Changes:**

* Core dependencies are no longer pinned to exact versions and now require ``numpy>=2.4``; results may differ slightly from environments with older ``numpy``, ``scipy`` and ``pandas``
* Simulation regions are now read from a BED file (``bed_file`` in the simulation config)

**New Features:**

* ``pyfrag.py stats`` exports fragment length and end motif distributions to CSV
* New script ``nmf_fragment_lengths.py`` for NMF decomposition of fragment length distributions (now with row-wise normalization)
* New script ``differential_end_motifs.py`` for differential end motif analysis
* New script ``learn_nuclease_params.py`` for learning nuclease parameters with ABC-SMC
* ``extract_mutated_reads.py --keep`` writes unmutated reads to a separate BAM file
* Simulator: major refactor with a probabilistic cleavage model, an improved periodicity model, a third Gaussian in length distributions, numerically fitted skew-normal parameters, more realistic end motifs and nuclease parameters, and parallel fragment generation across regions
* Comprehensive Sphinx documentation with HTML and PDF builds

**Bug Fixes:**

* Fixed an empty set of mutated reads being treated like a missing VCF
* ``pyfrag.py``: the output argument no longer has to come before the subcommand; fixed ``--version``

Version 0.5.1 (2025-07-16)
--------------------------

**New Features:**

* Added comprehensive simulation module
* Added unit tests
* Added Sphinx documentation
