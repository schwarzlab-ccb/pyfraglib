Step-by-Step Tutorial
=====================

This tutorial walks through a complete ``pyfraglib`` analysis from start to
finish by downloading a cohort of cfDNA samples, analyzing every sample
individually, comparing the two groups of the cohort with each other, and
plotting a summary figure.

We use the simulated cohort from our ``pyfraglib`` paper. It is freely
available on Zenodo and contains 40 samples in ``pyfraglib``'s FRAG format:

* 20 **normal** samples that mimic cfDNA from healthy individuals
* 20 **cancer** samples that mimic cfDNA from cancer patients; 85% of fragments
  are simulated identically to the **normal** samples and 15% are simulated
  to bear characteristics of circulating tumour DNA (tumour-derived fragments
  are generally shorter and have different end motifs and nucleosome footprints)

Each sample contains roughly one million fragments from 46 genomic regions of
50 kb each (reference genome hg19). If BAM files were the starting point of your
analysis, the same steps apply after you extracted FRAG files from said BAM files
with ``pyfrag.py extract`` (see :doc:`../cli/extract`).

.. contents:: Steps
   :local:
   :depth: 1


Requirements
------------

* ``pyfraglib`` **version 0.7.0 or newer**, installed as described in
  :doc:`../installation`. This provides the ``pyfrag.py`` command and the cohort-level scripts
  (``nmf_fragment_lengths.py``, ``differential_end_motifs.py``,
  ``differential_wps.py``).
* A Linux or macOS shell with ``curl`` and ``unzip``.
* About **7 GB of free disk space** (0.5 GB download, 0.5 GB unpacked data,
  about 6 GB of results).
* About **2 GB of memory** per sample that is processed at the same time.
* Time: processing one sample takes 1-2 minutes on a consumer laptop
  (:ref:`tutorial-step-5` shows how to process multiple samples in parallel)

Check that ``pyfraglib`` is installed and on your ``PATH``:

.. code-block:: bash

   pyfrag.py version

This should print the installed version.


Step 1: Set up a working directory
----------------------------------

Create a common working directory for the rest of this tutorial:

.. code-block:: bash

   mkdir pyfraglib_tutorial
   cd pyfraglib_tutorial


Step 2: Download and unpack the data
------------------------------------

All files needed for this tutorial are archived on Zenodo under
`10.5281/zenodo.21720982 <https://doi.org/10.5281/zenodo.21720982>`_. This
DOI always points to the latest version of the archive from which you can perform
a manual download. The commands below download version v3 (`10.5281/zenodo.24788367
<https://doi.org/10.5281/zenodo.24788367>`_) specifically, because that is the
latest version as of this writing.

.. code-block:: bash

   ZENODO="https://zenodo.org/records/24788367/files"

The archive contains two ZIP files. Download both into your working directory:

.. code-block:: bash

   curl -L -o simulated_frag_files.zip         "$ZENODO/simulated_frag_files.zip?download=1"
   curl -L -o pyfraglib_supplementary_code.zip "$ZENODO/pyfraglib_supplementary_code.zip?download=1"

The two files contain:

* ``simulated_frag_files.zip``: the 40 simulated samples, plus two small
  helper files for this tutorial, ``simulated_regions.bed`` and ``gmm_3.json``.
* ``pyfraglib_supplementary_code.zip``: the scripts that create the
  figures of the ``pyfraglib`` publication, plus the script
  ``tutorial_plot_summary.py`` that creates the summary figure in Step 7.

Verify that both downloads are complete and undamaged by comparing their MD5
checksums with the ones listed on Zenodo:

.. code-block:: bash

   md5sum simulated_frag_files.zip pyfraglib_supplementary_code.zip

Unpack the samples into a new directory called ``frags`` and move the two
helper files from there into the working directory:

.. code-block:: bash

   unzip simulated_frag_files.zip -d frags
   mv frags/simulated_regions.bed frags/gmm_3.json .

From the second archive, only the summary script is needed:

.. code-block:: bash

   unzip pyfraglib_supplementary_code.zip tutorial_plot_summary.py

Your working directory now contains:

.. code-block:: text

   pyfraglib_tutorial/
   ├── frags/
   │   ├── cancer/
   │   │   ├── cancer_001.frag
   │   │   ├── ...
   │   │   └── cancer_020.frag
   │   └── normal/
   │       ├── normal_001.frag
   │       ├── ...
   │       └── normal_020.frag
   ├── gmm_3.json
   ├── pyfraglib_supplementary_code.zip
   ├── simulated_frag_files.zip
   ├── simulated_regions.bed
   └── tutorial_plot_summary.py

The three helper files are:

* ``simulated_regions.bed``: the 46 genomic regions covered by the simulated
  samples (BED format). It is needed to calculate windowed protection scores
  (WPS) in Step 4.
* ``gmm_3.json``: a configuration file for fitting a Gaussian mixture model
  to the fragment length distribution in Step 4.
* ``tutorial_plot_summary.py``: the Python script that creates the summary
  figure in Step 7.

As an alternative to the Zenodo download, they can also be downloaded directly
from this page:
:download:`simulated_regions.bed <simulated_regions.bed>`,
:download:`gmm_3.json <gmm_3.json>` and
:download:`tutorial_plot_summary.py <tutorial_plot_summary.py>`.

Optional: look inside a FRAG file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A FRAG file stores one record per cfDNA fragment. You can load it with the
``pyfraglib`` Python API. Start ``python3`` in the working directory and run:

.. code-block:: python

   from pyfraglib import FragFile

   frags = FragFile("frags/cancer/cancer_001.frag").get_fragment_list()

   print("fragments:", frags.length())
   print("bogus fragments:", frags.count_bogus_fragments())
   print("mutated fragments:", frags.count_mutated_fragments())

   print(next(iter(frags)))  # the first fragment

   # the three most frequent 4-mer end motifs at the 5' end
   motifs_5p, motifs_3p, n = frags.count_endmotifs(4)
   print(sorted(motifs_5p.items(), key=lambda kv: -kv[1])[:3])


Step 3: Prepare the region file
-------------------------------

Windowed protection scores are calculated for the regions in a BED file.
``pyfraglib`` reads BED files with random access, which requires them to be
compressed with ``bgzip`` and indexed with ``tabix``. Both tools come with
``pysam``, which is installed together with ``pyfraglib``, so you can run
them from Python:

.. code-block:: bash

   python3 -c "
   import pysam
   pysam.tabix_compress('simulated_regions.bed', 'simulated_regions.bed.gz', force=True)
   pysam.tabix_index('simulated_regions.bed.gz', preset='bed', force=True)
   "

If you have ``htslib`` installed, the equivalent shell commands are
``bgzip -k simulated_regions.bed`` followed by
``tabix -p bed simulated_regions.bed.gz``.

Either way, you should now have the files ``simulated_regions.bed.gz`` and
``simulated_regions.bed.gz.tbi``.

.. note::

   The simulated data use hg19 chromosome names without a ``chr`` prefix
   (``1``, ``2``, ..., ``X``). For your own data, the chromosome names in the
   BED file must match those in your BAM/FRAG files, and the regions must be
   sorted by chromosome and start position.


Step 4: Analyse a single sample
-------------------------------

``pyfrag.py`` has one subcommand per type of per-sample analysis. We first
run each of them on one sample, ``cancer_001``, to see what they produce.
Every subcommand takes an output directory (``-o``) and a FRAG file
(``-f``), and creates the output directory if necessary. We write the
results of each sample to ``results/<sample>/<subcommand>/``.

4a. Fragment statistics and end motifs (``stats``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   pyfrag.py stats -o results/cancer_001/stats -f frags/cancer/cancer_001.frag

This writes:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - File
     - Content
   * - ``cancer_001_frag_stats.json``
     - Number of fragments, bogus fragments and mutated fragments.
   * - ``cancer_001_length_distribution.csv``
     - Fragment length histogram (columns ``fragment_length``, ``count``).
       Used by the NMF analysis in Step 6.
   * - ``cancer_001_k4_end_motifs.csv``
     - Counts of all 256 4-mer end motifs at the 5' and 3' fragment ends
       (columns ``motif_5p``, ``count_5p``, ``motif_3p``, ``count_3p``).
       Used by the differential end-motif analysis in Step 6.
   * - ``cancer_001_k4_5p_frag_end_motifs.png``,
       ``cancer_001_k4_3p_frag_end_motifs.png``
     - Bar plots of the end-motif frequencies.
   * - ``cancer_001_mut_frags_per_chrom.png``
     - Bar plot of (mutated) fragments per chromosome.

Use ``--kmer-length`` to count motifs of a different length (default: 4).

4b. Fragment lengths (``lengths``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   pyfrag.py lengths -o results/cancer_001/lengths -f frags/cancer/cancer_001.frag -c gmm_3.json

This plots the fragment length distribution and fits a Gaussian mixture
model (GMM) with three components, one each for mono-, di- and
tri-nucleosomal fragments. It writes:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - File
     - Content
   * - ``cancer_001_frags_len_kde.png``
     - Fragment length distribution (kernel density estimate).
   * - ``cancer_001_gmm_frags_len.png``
     - Length distribution with the fitted Gaussian components.
   * - ``cancer_001_gmm_frags_len.json``
     - Fitted means, standard deviations and weights (``estimated_means``,
       ``estimated_stds``, ``estimated_pis``) plus goodness-of-fit
       statistics.

For efficiency, the GMM is fitted to a random subsample of fragments (10% for
``gmm_3.json``, set by ``subsample_percentage``). The ``seed`` field in
``gmm_3.json`` fixes this subsample. Without a ``seed``, results differ slightly
between runs. For some samples, the optimizer fails on a particular subsample and
``pyfrag.py`` stops. Re-running the fit with a different seed will fix this
error for most samples. See :doc:`../cli/lengths` for all configuration options.

4c. Windowed protection scores (``scores``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   pyfrag.py scores -o results/cancer_001/scores -f frags/cancer/cancer_001.frag -b simulated_regions.bed.gz

This calculates the windowed protection score (WPS) at every position of the
46 regions. The WPS is high where fragments span a position completely,
i.e. where a nucleosome protected the DNA from digestion, so its periodic
pattern reflects nucleosome positioning. The command takes about one minute
and writes:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - File
     - Content
   * - ``wps_metrics_cancer_001.csv``
     - One row per region with summary metrics of the WPS signal: number of
       nucleosome peaks (``n_peaks``), peak spacing (``mean_peak_dist``,
       ``median_peak_dist``), peak prominence and width, and
       ``power_170``, the strength of the ~170 bp nucleosome periodicity.
       Used by the differential WPS analysis in Step 6.
   * - ``global_sample_metrics.csv``
     - One row with sample-level metrics: end-motif diversity (Shannon and
       Simpson indices) and the medians of the per-region WPS metrics.
   * - ``wps_cancer_001.csv``
     - The smoothed WPS at every position (for large genomic regions, this
       file might get large).
   * - ``cancer_001_wps.png``, ``cancer_001_wps_spectrum.png``
     - WPS profiles and their frequency spectra.

The data are hg19, which is the default. For hg38 data, add ``--hg38``.


.. _tutorial-step-5:

Step 5: Analyse all samples
---------------------------

The cohort-level analyses in Step 6 need the output of ``stats`` and
``scores`` for every sample. Run both subcommands for all 40 samples with a
shell loop:

.. code-block:: bash

   for f in frags/*/*.frag; do
       s=$(basename "$f" .frag)
       echo "processing $s"
       pyfrag.py stats  -o "results/$s/stats"  -f "$f"
       pyfrag.py scores -o "results/$s/scores" -f "$f" -b simulated_regions.bed.gz
   done

To speed things up, you can process several samples at the same time as
follows:

.. code-block:: bash

   cat > run_sample.sh << 'EOF'
   #!/usr/bin/env bash
   f="$1"
   s=$(basename "$f" .frag)
   pyfrag.py stats  -o "results/$s/stats"  -f "$f"
   pyfrag.py scores -o "results/$s/scores" -f "$f" -b simulated_regions.bed.gz
   EOF
   chmod +x run_sample.sh

   ls frags/*/*.frag | xargs -P 6 -n 1 ./run_sample.sh

.. note::

   ``pyfrag.py`` also has a batch mode that processes a whole directory
   (``-d frags/normal`` instead of ``-f``). It keeps all samples in memory
   at once, so it is only suitable for small cohorts. For large cohorts on a
   compute cluster, use the Nextflow pipeline in ``tools/pipeline.nf`` of
   the ``pyfraglib`` repository.


Step 6: Compare the cohort
--------------------------

Cohort-level analyses combine the per-sample results. We store their input
lists and results in a directory called ``cohort``:

.. code-block:: bash

   mkdir -p cohort

6a. Fragment length signatures (NMF)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Non-negative matrix factorization (NMF) decomposes the fragment length
distributions of all samples into a small number of *signatures* (typical
length profiles) and, for each sample, the contribution of each signature.
Unlike the differential analyses below, it does not use the group labels.

``nmf_fragment_lengths.py`` expects a text file that lists one length
distribution CSV per line. Create it, then run the NMF with two signatures:

.. code-block:: bash

   ls results/*/stats/*_length_distribution.csv > cohort/length_files.txt

   nmf_fragment_lengths.py -f cohort/length_files.txt -n 2 -o cohort/nmf

This writes to ``cohort/nmf/``:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - File
     - Content
   * - ``nmf_signatures.csv``
     - The signatures: one row per signature (``Component_1``,
       ``Component_2``), one column per fragment length.
   * - ``nmf_mixing_coefficients.csv``
     - One row per sample with the loading of each signature. These are the
       raw NMF loadings; Step 7 shows how to convert them into fractions
       that sum to 1 per sample.
   * - ``nmf_signatures.png``, ``nmf_sample_composition.png``,
       ``nmf_component_weights.png``
     - Plots of the signatures and the per-sample loadings.

With ``-s cohort/nmf/nmf_signatures.csv``, the script projects new samples
onto existing signatures instead of fitting new ones (see
:doc:`../cli/scripts`).

6b. Differential end motifs
~~~~~~~~~~~~~~~~~~~~~~~~~~~

``differential_end_motifs.py`` tests every 4-mer end motif (256 motifs at
each fragment end, 512 tests in total) for a difference between two groups,
using Wilcoxon rank-sum tests and Benjamini-Hochberg correction for multiple
testing. The two groups are defined in a JSON file with the keys
``group_a`` and ``group_b``, each holding a list of end-motif CSV files.
Fold changes are reported as ``group_b`` relative to ``group_a``. To create
the JSON file, the following Python snippet collects the file paths from Step 5
and also creates the corresponding file for the WPS analysis in 6c:

.. code-block:: bash

   python3 - << 'EOF'
   import glob
   import json

   motifs = {
       "group_a": sorted(glob.glob("results/normal_*/stats/*_k4_end_motifs.csv")),
       "group_b": sorted(glob.glob("results/cancer_*/stats/*_k4_end_motifs.csv")),
   }
   wps = {
       "group_a": sorted(glob.glob("results/normal_*/scores/wps_metrics_*.csv")),
       "group_b": sorted(glob.glob("results/cancer_*/scores/wps_metrics_*.csv")),
   }
   with open("cohort/motif_groups.json", "w") as f:
       json.dump(motifs, f, indent=2)
   with open("cohort/wps_groups.json", "w") as f:
       json.dump(wps, f, indent=2)
   EOF

The resulting ``cohort/motif_groups.json`` looks like this (shortened):

.. code-block:: json

   {
     "group_a": [
       "results/normal_001/stats/normal_001_k4_end_motifs.csv",
       "results/normal_002/stats/normal_002_k4_end_motifs.csv"
     ],
     "group_b": [
       "results/cancer_001/stats/cancer_001_k4_end_motifs.csv",
       "results/cancer_002/stats/cancer_002_k4_end_motifs.csv"
     ]
   }

Then run the analysis:

.. code-block:: bash

   differential_end_motifs.py -c cohort/motif_groups.json -o cohort/diff_motifs

It writes ``differential_results.csv`` with one row per motif (motif name,
group means and standard deviations, ``log_fold_change``, ``p_value``,
``effect_size``, ``p_adjusted`` and ``significant``) as well as a volcano
plot, an effect-size distribution and a bar plot of the top motifs.

6c. Differential WPS
~~~~~~~~~~~~~~~~~~~~

``differential_wps.py`` works the same way for the per-region WPS metrics.
By default it tests ``power_170``, the strength of the nucleosome
periodicity, in each region:

.. code-block:: bash

   differential_wps.py -c cohort/wps_groups.json -o cohort/diff_wps

It writes ``differential_wps_results_power_170.csv`` with one row per region,
a volcano plot and an effect-size plot. Use ``--metric`` to test another
column of the ``wps_metrics_*.csv`` files, e.g. ``--metric n_peaks``.
Regions without enough data in at least three samples per group are skipped
(``--min-samples-per-group``).


Step 7: Plot a summary
----------------------

Finally, ``tutorial_plot_summary.py`` (unpacked in Step 2) combines the
results of Steps 5 and 6 into one figure. Run it from the working directory:

.. code-block:: bash

   python3 tutorial_plot_summary.py

It writes the figure to ``summary.png``:

.. figure:: summary.png
   :alt: Summary of the tutorial analysis
   :width: 900px
   :align: center

   Summary of the simulated cohort. (a) Mean fragment length distribution
   per group. (b) Per-sample fraction of the two NMF signatures. (c)
   Differential end motifs. (d) Differential WPS ``power_170`` per region,
   with the three most significant regions labelled. Red points in (c) and
   (d) are significant at FDR < 0.05.

The figure shows the expected differences between the groups:

* **(a)** Cancer samples contain more short fragments (below ~150 bp). The
  tumour-derived fraction of cfDNA is shorter than blood-derived cfDNA.
* **(b)** Without knowing the groups, NMF finds a signature that peaks at
  166 bp and one that peaks at 156 bp. Normal samples consist almost
  entirely of the 166 bp signature, while the 156 bp signature makes up
  about 25% of every cancer sample.
* **(c)** About half of all end motifs differ between the groups, reflecting
  the different nuclease cleavage preferences of tumour-derived cfDNA.
* **(d)** In the regions that differ, the nucleosome periodicity is weaker
  in cancer samples, because the tumour fraction has a different nucleosome
  footprint than blood cells.

The script serves as an example that can be adapted to your own cohort.


Final directory layout
----------------------

After all steps, your working directory looks like this:

.. code-block:: text

   pyfraglib_tutorial/
   ├── cohort/
   │   ├── diff_motifs/          # Step 6b
   │   ├── diff_wps/             # Step 6c
   │   ├── nmf/                  # Step 6a
   │   ├── length_files.txt
   │   ├── motif_groups.json
   │   └── wps_groups.json
   ├── frags/
   │   ├── cancer/               # 20 FRAG files
   │   └── normal/               # 20 FRAG files
   ├── results/
   │   ├── cancer_001/
   │   │   ├── lengths/          # Step 4b (cancer_001 only)
   │   │   ├── scores/           # Step 4c / Step 5
   │   │   └── stats/            # Step 4a / Step 5
   │   └── ...                   # one directory per sample
   ├── gmm_3.json
   ├── simulated_regions.bed
   ├── simulated_regions.bed.gz
   ├── simulated_regions.bed.gz.tbi
   ├── summary.png
   └── tutorial_plot_summary.py


Applying this to your own data
------------------------------

To analyse your own cohort, replace Steps 2 and 3 with:

1. Extract one FRAG file per BAM file with ``pyfrag.py extract`` (see
   :doc:`../cli/extract`). BAM files must be coordinate-sorted and indexed.
2. Provide a BED file with the regions of interest (e.g. transcription start
   sites, which ``download_tss_annos.py`` can fetch; see
   :doc:`../cli/scripts`) and compress and index it as in Step 3.

Steps 4 to 7 then work unchanged, apart from adjusting the sample names, the
group definitions in Step 6b and, for hg38 data, adding ``--hg38`` as a
command flag.
