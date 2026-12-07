"""
Fragment Processing and BAM File Analysis
=========================================

This module provides the core data structures and functions for processing
cell-free DNA (cfDNA) fragments from BAM files. It includes the fundamental
``Fragment`` class with support for both paired-end and single-end (Nanopore)
sequencing data.

Key Classes
-----------
- :class:`Fragment`: Individual cfDNA fragment with genomic coordinates and
  properties
- :class:`FragmentList`: Collection of fragments from a single sample
- :class:`FragmentCollection`: Multi-sample fragment collection for batch
  processing
- :class:`IntervalTable`: Efficient genomic interval management using interval
  trees (was mostly used in older versions of certain algorithms, but actively
  used for test cases)

Core Features
-------------
- **BAM File Processing**: Extract fragments from BAM files
- **Mutation Annotation**: Link VCF variants to BAM reads for mutated fragment
  identification
- **Quality Control**: Filter bogus fragments and apply quality thresholds
- **Batch Processing**: Parallel processing of multiple BAM files
- **Serialization**: Save/load fragment data in compressed .frag format

Fragment Properties
-------------------
Each Fragment contains:

- **Chromosome**: Standardized name of contig from which the fragment
  originates
- **Genomic Coordinates**: Start and end positions (0-based)
- **Length**: Fragment length in base pairs
- **End Motifs**: 5' and 3' end sequences (k-mers)
- **Mutation Status**: Whether fragment contains variants
- **Quality Flags**: Bogus fragment detection and quality metrics

Please see the class documentation for additional information.

Example Usage
-------------
Basic fragment extraction and analysis:

.. code-block:: python

    from pyfraglib.fragment import Fragment, FragmentList

    # Extract fragments from BAM file
    fragments = Fragment.from_bam("sample.bam", "variants.vcf")

    # Access fragment properties
    for fragment in fragments:
        print(f"Fragment at {fragment.chrom}:{fragment.start_pos}-"
              f"{fragment.end_pos}")
        print(f"Length: {fragment.length} bp")
        print(f"5' motif: {fragment.end5p}")
        print(f"3' motif: {fragment.end3p}")
        print(f"Mutated: {fragment.is_mutated}")

    # Filter out bogus fragments
    clean_fragments = FragmentList([f for f in fragments if not f.is_bogus])

    # Save to file
    clean_fragments.to_frag_file("sample_clean", "output/")

Batch Processing
----------------
Process multiple BAM files efficiently:

.. code-block:: python

    from pyfraglib.fragment import Fragment

    # Process multiple BAM files in parallel
    bam_files = ["sample1.bam", "sample2.bam", "sample3.bam"]
    vcf_files = ["sample1.vcf", "sample2.vcf", "sample3.vcf"]

    # Batch processing to .frag files.
    Fragment.bams_to_frags(bam_files, vcf_files, "output/")

    # Load all fragments into memory
    fragment_collection = Fragment.from_bams(bam_files, vcf_files)

Importantly, we discourage this method of processing larger sets of samples.
With >20 samples, we recommend using the Nextflow pipeline we are providing.

Interval Operations
-------------------
Efficient genomic interval queries:

.. code-block:: python

    from pyfraglib.fragment import IntervalTable

    # Create interval table
    intervals = IntervalTable()
    intervals.add_bed_file("regions.bed")

    # Find overlapping fragments
    overlapping_fragments = intervals.find_overlapping_fragments(fragments)

    # Check if fragment overlaps any interval
    for fragment in fragments:
        if intervals.overlaps(
            fragment.chrom, fragment.start_pos, fragment.end_pos
        ):
            print(f"Fragment {fragment} overlaps with intervals")

Quality Control
---------------
Fragment quality assessment and filtering:

.. code-block:: python

    from pyfraglib.fragment import Fragment, FragmentList

    # Extract with quality filtering
    fragments = Fragment.from_bam("sample.bam", "variants.vcf")

    # Count quality metrics
    total_fragments = len(fragments)
    bogus_fragments = sum(1 for f in fragments if f.is_bogus)
    mutated_fragments = sum(1 for f in fragments if f.is_mutated)

    print(f"Total fragments: {total_fragments}")
    print(f"Bogus fragments: {bogus_fragments} "
          f"({bogus_fragments/total_fragments:.1%})")
    print(f"Mutated fragments: {mutated_fragments} "
          f"({mutated_fragments/total_fragments:.1%})")

    # Apply additional filtering
    high_quality_fragments = FragmentList([
        f for f in fragments
        if not f.is_bogus and f.length >= 50 and f.length <= 500
    ])

Nanopore Support
----------------
Support for single-end long-read sequencing is implemented generically, but
only tested using Nanopore datasets. Thus, the respective options are named
"nanopore" instead of "long-read, single-ended sequencing":

.. code-block:: python

    from pyfraglib.fragment import Fragment

    # Process Nanopore BAM file
    nanopore_fragments = Fragment.from_bam("nanopore.bam", is_nanopore=True)

Constants
---------
- :const:`INSERT_SIZE_UPPER_BOUND`: Maximum allowed insert size (900 bp)
- :const:`MIN_MAPQ`: Minimum mapping quality threshold (20)
- :const:`DEFAULT_KMER_LEN`: Default k-mer length for end motifs (3)
- :const:`MAX_KMER_LEN`: Maximum k-mer length for end motifs (4)
- :const:`VALID_CHROMOSOME_NAMES`: List of valid chromosome names

Thread Safety
-------------
The Fragment class is immutable and thus thread-safe. Collection classes use
appropriate locking mechanisms for concurrent access. BAM file processing uses
multiprocessing for parallel execution across multiple files - which again is
not recommended for larger datasets (see above).

Performance Considerations
--------------------------
- Use :func:`bams_to_frags` for large-scale processing to avoid memory issues;
  or even better, use the provided Nextflow pipeline
- Fragment collections are memory-intensive
- Interval trees provide O(log n) query performance for genomic overlaps

License
-------
This file is part of ``pyfraglib``, a software suite to calculate fragmentomics
features from cfDNA and perform downstream analyses.

Copyright (C) 2025 Daniel Schütte, daniel.schuette@iccb-cologne.org

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version. This program is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
more details. You should have received a copy of the GNU General Public
License along with this program. If not, see <https://www.gnu.org/licenses/>.
"""
import gc
import logging
import os
import pysam
import tqdm

import pyarrow as pa
import pyarrow.parquet as pq

from collections import defaultdict
from dataclasses import dataclass
from functools import partial
from intervaltree import IntervalTree, Interval
from multiprocessing import Pool
from pyfraglib.core import fail, PyfragManager, detect_cpus, \
                           homogenize_to_chrom_naming_convention, \
                           get_logger
from typing import Callable, Final, Generator, Optional, Never, cast

INSERT_SIZE_UPPER_BOUND: Final = 900
MIN_MAPQ: Final = 20
DEFAULT_KMER_LEN: Final = 3
MAX_KMER_LEN: Final = 4
UNKNOWN_END: Final[str] = "N" * MAX_KMER_LEN

# @NOTE(ds): SAM flag bits. Testing ``read.flag`` against these once per read
# is much cheaper than querying several ``pysam`` properties.
_FLAG_PROPER_PAIR: Final[int] = 0x2
_FLAG_UNMAPPED: Final[int] = 0x4
_FLAG_REVERSE: Final[int] = 0x10
_FLAG_READ1: Final[int] = 0x40
_FLAG_READ2: Final[int] = 0x80
_FLAG_SECONDARY: Final[int] = 0x100
_FLAG_DUPLICATE: Final[int] = 0x400
_FLAG_SUPPLEMENTARY: Final[int] = 0x800
VALID_CHROMOSOME_NAMES: Final = [str(x) for x in range(1, 23)] + \
                                ["chr{}".format(x) for x in range(1, 23)] + \
                                ["X", "x", "Y", "y", "chrX", "chrY", "M", "m"]
_VALID_CHROMOSOME_SET: Final[frozenset[str]] = \
    frozenset(VALID_CHROMOSOME_NAMES)

FRAG_SCHEMA: pa.Schema = pa.schema([  # type: ignore
    pa.field("start_pos", pa.int64(), nullable=False),
    pa.field("end_pos", pa.int64(), nullable=False),
    pa.field("length", pa.int64(), nullable=False),
    pa.field("chrom", pa.string(), nullable=False),
    pa.field("is_forward", pa.bool_(), nullable=False),
    pa.field("end5p", pa.string(), nullable=False),
    pa.field("end3p", pa.string(), nullable=False),
    pa.field("is_bogus", pa.bool_(), nullable=False),
    pa.field("is_mutated", pa.bool_(), nullable=True),
])


@dataclass(slots=True)
class Fragment:
    """
    Serializable container for cell-free DNA fragment data.

    This class represents a single cfDNA fragment extracted from BAM file
    alignment data, containing all relevant information for downstream
    fragmentomics analysis. Fragments are immutable once created and include
    quality control flags for reliable analysis.

    The Fragment class serves as the fundamental data structure throughout
    ``pyfraglib``, supporting both paired-end and single-end sequencing data
    as well as mutation annotations.

    See Also
    --------
    :class:`FragmentList` : Collection of fragments from single sample
    :class:`FragmentCollection` : Multi-sample fragment collections
    :class:`FragFile` : Reading/writing .frag files
    :mod:`pyfraglib.stats` : Fragment statistics and visualization
    """

    #: First aligned position of this fragment (0-based).
    start_pos: int

    #: One past the last aligned position of this fragment.
    end_pos: int

    #: Contig on which this fragment is located.
    chrom: str

    #: Flag indicating the directionality of this fragment.
    is_forward: bool

    #: Length of this fragment in base pairs.
    length: int

    #: Bases at the 5' end of this fragment (5' -> 3' orientation).
    end5p: str

    #: Bases at the 3' end of this fragment (5' -> 3' orientation).
    end3p: str

    #: Flag indicating whether this is a bogus fragment
    #: (see module- and class-level documentation for definition).
    is_bogus: bool

    #: Flag indicating whether this fragment carries a mutation, potentially
    #: identifying it as a tumor-derived fragment.
    is_mutated: Optional[bool]

    def __init__(
        self, read: pysam.AlignedSegment, mate: Optional[pysam.AlignedSegment],
        mutated_reads: Optional[set[str]],
        max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
        min_mapq: int = MIN_MAPQ
    ) -> None:
        """
        Initialize a Fragment from BAM alignment data.

        Creates a Fragment object from pysam AlignedSegment data, handling both
        paired-end and single-end sequencing reads. Automatically determines
        fragment coordinates, end motifs, quality flags, and mutation status.

        Args:
            read: Primary aligned read from BAM file. Must be a valid pysam
                AlignedSegment with proper alignment information.
            mate: Mate read for paired-end data, or None for single-end data.
                When None, fragment is processed as single-ended, i.e. Nanopore
            mutated_reads: Set of read names that contain mutations, or None
                if mutation annotation is not available. Used to mark fragments
                as mutated based on VCF analysis.
            max_insert_size: Upper bound on fragment insert size in bp; used
                by :meth:`_determine_bogus`. Defaults to
                :data:`INSERT_SIZE_UPPER_BOUND`.
            min_mapq: Minimum per-read mapping quality; used by
                :meth:`_determine_bogus`. Defaults to :data:`MIN_MAPQ`.

        Note:
            * Paired-end processing requires both reads to be properly aligned
            * Single-end processing uses the full aligned sequence of the read
            * Fragment coordinates follow BAM 0-based conventions
            * Quality filtering and bogus detection are applied automatically
        """
        if not mate:
            self._init_single_ended(read, mutated_reads,
                                    max_insert_size, min_mapq)
        else:
            self._init_paired_ended(read, mate, mutated_reads,
                                    max_insert_size, min_mapq)

    def _init_paired_ended(
        self, read: pysam.AlignedSegment, mate: pysam.AlignedSegment,
        mutated_reads: Optional[set[str]],
        max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
        min_mapq: int = MIN_MAPQ
    ) -> None:
        # @NOTE(ds): We do all genomic calculations and quality checks for
        # paired-end reads in one function. It runs once per fragment, so
        # every ``pysam`` property (comparatively expensive) is read once and
        # orientation checks use the SAM flag bits directly.
        s1: int = read.reference_start
        s2: int = mate.reference_start
        e1: Optional[int] = read.reference_end
        e2: Optional[int] = mate.reference_end
        chrom: Optional[str] = read.reference_name

        # @NOTE(ds): We are only looking at aligned, paired reads so we should
        # never encounter the following error.
        if not (e1 and e2 and chrom):
            fail("_init_paired_ended: possibly unmapped read")
        assert (s1 < e1) and (s2 < e2)

        flag1: int = read.flag
        flag2: int = mate.flag
        tlen1: int = read.template_length
        tlen2: int = mate.template_length

        left_read: pysam.AlignedSegment
        right_read: pysam.AlignedSegment
        left_flag: int
        right_flag: int
        left_tlen: int
        if s1 < s2:
            left_read, left_flag, left_tlen = read, flag1, tlen1
            right_read, right_flag = mate, flag2
        else:
            # @BUG(ds): Unclear how we should handle cases of overlapping
            # reads (i.e. ``s1 == s2``).
            left_read, left_flag, left_tlen = mate, flag2, tlen2
            right_read, right_flag = read, flag1

        start_pos: int = min(s1, s2)
        end_pos: int = max(e1, e2)
        length: int = abs(left_tlen)
        self.start_pos = start_pos
        self.end_pos = end_pos
        self.chrom = chrom
        self.length = length

        # @BUG(ds): Fragile code ahead!
        # @BUG(ds): We did not choose ``read.query_alignment_sequence``. See
        # the ``pysam`` docs for info on differences between the two. Also,
        # sometimes there are Ns in the sequence.
        left_seq: Optional[str] = left_read.query_sequence
        right_seq: Optional[str] = right_read.query_sequence
        assert left_seq
        assert right_seq

        # We could consider different read pair orientations. It seems to be
        # the safest (i.e. most conservative) option to just consider FR
        # read pairs, though.
        if not left_flag & _FLAG_REVERSE and right_flag & _FLAG_REVERSE:
            # According to ``pysam``, the reverse read is already reverse-
            # complemented. Thus, we shouldn't have to do anything, really.
            self.end5p = left_seq[0:MAX_KMER_LEN]
            self.end3p = right_seq[-MAX_KMER_LEN:]
        else:
            self.end5p = self.end3p = UNKNOWN_END

        # @BUG(ds): Fragile code ahead!
        if left_flag & _FLAG_READ1:
            self.is_forward = not left_flag & _FLAG_REVERSE
        else:
            self.is_forward = not right_flag & _FLAG_REVERSE

        if mutated_reads is None:
            self.is_mutated = None
        else:
            self.is_mutated = (read.query_name in mutated_reads or
                               mate.query_name in mutated_reads)

        # @NOTE(ds): Quality checks (see ``_determine_bogus`` for the single-
        # ended counterpart). 'N' bases in end motifs and non-standard
        # chromosomes make a fragment bogus.
        is_bogus: bool = ("N" in self.end5p or "N" in self.end3p or
                          chrom not in _VALID_CHROMOSOME_SET)

        # @NOTE(ds): A whole lot of length-related conditions might define a
        # fragment to be bogus.
        if length >= max_insert_size or length <= 0:
            is_bogus = True
        elif length != (end_pos - start_pos) or abs(tlen1) != abs(tlen2):
            is_bogus = True

        if read.mapping_quality < min_mapq or mate.mapping_quality < min_mapq:
            is_bogus = True

        # @NOTE(ds): Pairing across contigs and unmatched read orientations
        # (two read1s or two read2s) are also unexpected and constitute
        # bogus'ness.
        if read.reference_id != mate.reference_id:
            is_bogus = True
        elif flag1 & flag2 & (_FLAG_READ1 | _FLAG_READ2):
            is_bogus = True

        self.is_bogus = is_bogus

    def _init_single_ended(
        self, read: pysam.AlignedSegment,
        mutated_reads: Optional[set[str]],
        max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
        min_mapq: int = MIN_MAPQ
    ) -> None:
        assert read.reference_end
        assert read.reference_name

        self.start_pos = read.reference_start
        self.end_pos = read.reference_end
        self.chrom = read.reference_name
        self.length = self.end_pos - self.start_pos
        self.is_mutated = (read.query_name in mutated_reads
                           if mutated_reads else None)
        self.is_forward = read.is_forward

        # @NOTE(ds): Long reads oftentimes carry soft-clipped adapter/barcode
        # sequence. But for our purposes, end motifs must come from the aligned
        # bases only, i.e. the actual fragment ends at ``reference_start``
        # and ``reference_end``. Additionally, a single-end read only observes
        # one fragment end reliably (the one where sequencing starts). The
        # other end has strong base-calling bias. Thus, forward reads start at
        # the 5' end, reverse reads at the 3' end. The untrusted end is set to
        # ``UNKNOWN_END`` and is ignored by motif counting.
        self.end3p = self.end5p = UNKNOWN_END
        aligned_seq: Optional[str] = read.query_alignment_sequence
        if aligned_seq and len(aligned_seq) >= MAX_KMER_LEN:
            if self.is_forward:
                self.end5p = aligned_seq[0:MAX_KMER_LEN]
            else:
                self.end3p = aligned_seq[-MAX_KMER_LEN:]

        self.is_bogus = self._determine_bogus(
            read, max_insert_size, min_mapq
        )

    def _determine_bogus(
        self, read: pysam.AlignedSegment,
        max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
        min_mapq: int = MIN_MAPQ
    ) -> bool:
        """
        Determine if a single-ended fragment should be marked as bogus (low
        quality). Importantly, this method must be called after *all*
        fragment initialization code has run. Paired-end fragments are
        checked in :meth:`_init_paired_ended`.

        Quality Filters Applied:

        * **Sequence quality**: 'N' bases in the observed end motif
        * **Chromosome validation**: Non-standard chromosome names
        * **Length constraints**: Fragments outside 1 to
          ``max_insert_size - 1`` bp
        * **Mapping quality**: MAPQ below ``min_mapq``

        Args:
            read: Aligned read for quality assessment.

        Returns:
            bool: True if fragment fails quality filters, False otherwise

        Note:
            * Failed fragments are marked but not automatically removed
        """
        is_bogus: bool = False

        observed_end: str = self.end5p if self.is_forward else self.end3p
        if "N" in observed_end:
            is_bogus = True
        if self.chrom not in _VALID_CHROMOSOME_SET:
            is_bogus = True
        if self.length >= max_insert_size or self.length <= 0:
            is_bogus = True
        if read.mapping_quality < min_mapq:
            is_bogus = True

        return is_bogus

    # @NOTE(ds): In the returned tuple, the first member is 5' and the
    # second member 3'.
    def get_end_motifs(self, kmer_len: int) -> tuple[str, str]:
        """
        Extract k-mer sequences from fragment ends.

        Retrieves nucleotide sequences from the 5' and 3' ends of the fragment
        for motif analysis. These end motifs reflect nuclease cleavage patterns
        and can be used for diversity analysis and tissue-specific signatures.

        Args:
            kmer_len: Length of k-mer sequences to extract. Must be between
                1 and MAX_KMER_LEN (4). Invalid lengths are automatically
                adjusted to DEFAULT_KMER_LEN (3) with a warning.

        Returns:
            tuple[str, str]: A tuple containing (5p_motif, 3p_motif).
            Both motifs are nucleotide sequences of the specified length.

        Note:
            * Motifs are extracted from stored end sequences during fragment
              creation
            * Invalid k-mer lengths trigger automatic correction and logging
            * Used primarily for motif diversity and cleavage pattern analysis

        Example:
            Extract 4-mer end motifs::

                # Get 4-mer sequences from fragment ends
                motif_5p, motif_3p = fragment.get_end_motifs(4)
                print(f"5' motif: {motif_5p}")
                print(f"3' motif: {motif_3p}")
        """
        logger: logging.Logger = get_logger()
        if (kmer_len < 0) or (kmer_len > MAX_KMER_LEN):
            logger.warning(
                f"invalid kmer length {kmer_len}, using {DEFAULT_KMER_LEN}"
            )
            kmer_len = DEFAULT_KMER_LEN
        kmer5p: str = self.end5p[0:kmer_len]
        kmer3p: str = self.end3p[-kmer_len:]
        return (kmer5p, kmer3p)

    @staticmethod
    def from_bam(filepath: str, vcfpath: Optional[str],
                 is_nanopore: bool = False,
                 max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
                 min_mapq: int = MIN_MAPQ,
                 skip_supplementary: bool = False,
                 require_proper_pair: bool = False,
                 threads: int = 1) -> "FragmentList":
        """
        Extract fragments from a BAM file with optional mutation annotation.

        Processes a BAM file to extract cfDNA fragments, applying quality
        filtering and optionally annotating fragments that contain mutations
        from a VCF file. Supports both paired-end and single-end (Nanopore)
        sequencing data.

        Processing includes:
            - **Quality filtering**: MAPQ >= 20, proper fragment lengths
            - **Duplicate handling**: Automatic detection and filtering
            - **Mutation annotation**: Links VCF variants to BAM reads
            - **Progress tracking**: Visual progress bar for large files
            - **Memory optimization**: Efficient read caching and cleanup

        Args:
            filepath: Path to indexed BAM file. Must have corresponding
                .bai index.
            vcfpath: Optional path to VCF file for mutation annotation.
                If provided, fragments containing variants will be marked as
                mutated.
            is_nanopore: Whether to process as single-end (Nanopore) data.
                Default False assumes paired-end Illumina data. For
                single-end data, only the end where the read starts is
                trusted for end motifs (5' for forward, 3' for reverse
                reads); the other end is stored as ``UNKNOWN_END``.
            skip_supplementary: If True, secondary and supplementary
                alignments are ignored so that each molecule yields at most
                one fragment. Default False. Recommended for long-read data,
                where split and multi-mapping alignments are common.
            require_proper_pair: If True, paired-end reads without the
                proper-pair flag (0x2) are ignored. Default False. Aligners
                like bwa mem set 0x2 from an insert-size range estimated per
                sample, so this removes most dinucleosomal (and some very
                short) fragments. Cannot be combined with ``is_nanopore``.
            threads: Number of htslib threads used to decompress the BAM
                file. Default 1. Values above about 4 rarely help.

        Returns:
            FragmentList: List of extracted fragments with quality metrics
            and optional mutation annotations.

        Raises:
            SystemExit: If BAM file lacks required index or processing fails.

        Example:
            Extract fragments with mutation annotation::

                from pyfraglib.fragment import Fragment

                # Basic extraction without mutations
                fragments = Fragment.from_bam("sample.bam", None)

                # With mutation annotation
                fragments = Fragment.from_bam("sample.bam", "variants.vcf")

                print(f"Extracted {len(fragments)} fragments")
                print(f"Bogus fragments: {fragments.count_bogus_fragments()}")

        See Also:
            * :func:`Fragment.from_bams`: Process multiple files in parallel
            * :func:`Fragment.bams_to_frags`: Batch processing to .frag files
        """
        logger: logging.Logger = get_logger()

        if is_nanopore and require_proper_pair:
            fail("require_proper_pair needs paired-end data, but "
                 "is_nanopore is set")

        bam_file: pysam.AlignmentFile = pysam.AlignmentFile(
            filepath, threads=threads
        )
        if not bam_file.has_index():
            fail("please create an index for BAM file ``{}``".format(filepath))

        mut_reads: Optional[set[str]] = None
        if vcfpath:
            vcf_file: pysam.VariantFile = pysam.VariantFile(vcfpath)
            mut_reads = Fragment.build_mutated_reads_set(bam_file, vcf_file)

        # @NOTE(ds): ``idxstats`` should not fail because a BAI must exist.
        idxstats_output: str = pysam.idxstats(filepath)  # type: ignore
        idxstats_total_reads: int = sum(
            int(line.split('\t')[2]) + int(line.split('\t')[3])
            for line
            in idxstats_output.splitlines()
        )
        # @NOTE(ds): In the following loops, we don't want to do updates for
        # every read, even though ``tqdm`` is supposed to be very fast.
        increment: int = 100_000
        progress_bar: tqdm.tqdm[Never]

        num_total_reads: int = 0
        num_duplicates: int = 0
        fragments: FragmentList = FragmentList()

        # @NOTE(ds): The loops below allocate millions of objects (reads,
        # fragments) that never form reference cycles. They still trigger
        # Python's cyclic garbage collector over and over for nothing,
        # really. Reference counting frees everything as usual, so we
        # pause the collector while reading the BAM file.
        gc_was_enabled: bool = gc.isenabled()
        gc.disable()
        try:
            if is_nanopore:
                logger.info(
                    "processing BAM file ``{}`` as single-ended".format(
                        filepath))
                progress_bar = tqdm.tqdm(total=idxstats_total_reads,
                                         leave=False)
                num_unmapped_se: int = 0
                num_non_primary: int = 0

                for read in bam_file.fetch():
                    assert read.query_name

                    num_total_reads += 1
                    if (num_total_reads % increment == 0):
                        progress_bar.update(increment)

                    if read.is_unmapped:
                        num_unmapped_se += 1
                    elif skip_supplementary and (read.is_secondary or
                                                 read.is_supplementary):
                        num_non_primary += 1
                    elif read.is_duplicate:
                        num_duplicates += 1
                    else:
                        fragments.append(Fragment(read, None, mut_reads,
                                                  max_insert_size, min_mapq))

                progress_bar.close()
                logger.info(
                    "total reads: {}, unmapped: {}%, skipped secondary/"
                    "supplementary: {}%, duplicates: {}%".format(
                        num_total_reads,
                        round(100*num_unmapped_se/num_total_reads, 3),
                        round(100*num_non_primary/num_total_reads, 3),
                        round(100*num_duplicates/num_total_reads, 3)))
            else:
                logger.info(
                    "processing BAM file ``{}`` as paired-ended".format(
                        filepath))
                progress_bar = tqdm.tqdm(total=idxstats_total_reads,
                                         leave=False)

                num_unmapped: int = 0
                num_non_primary_pe: int = 0
                num_improper: int = 0
                read_cache: dict[str, pysam.AlignedSegment] = {}

                # @NOTE(ds): This loop runs once per read, so it reads the
                # flag once and rejects unusable reads with a single bitmask
                # test. The detailed checks only run for those rejected reads,
                # to keep the counters for the log.
                non_primary_mask: int = _FLAG_SECONDARY | _FLAG_SUPPLEMENTARY
                skip_mask: int = _FLAG_UNMAPPED | _FLAG_DUPLICATE
                if skip_supplementary:
                    skip_mask |= non_primary_mask

                for read in bam_file.fetch():
                    num_total_reads += 1
                    if (num_total_reads % increment == 0):
                        progress_bar.update(increment)

                    flag: int = read.flag
                    if flag & skip_mask:
                        if flag & _FLAG_UNMAPPED:
                            num_unmapped += 1
                        if flag & _FLAG_DUPLICATE:
                            num_duplicates += 1
                        if skip_supplementary and flag & non_primary_mask:
                            num_non_primary_pe += 1
                        continue

                    # @NOTE(ds): By default, we do not use
                    # ``is_proper_pair`` because aligners set flag 0x2 from an
                    # estimated insert size range (bwa mem drops most
                    # dinucleosomal fragments that way) or set it incorrectly.
                    # We just find our pairs ourselves. ``require_proper_pair``
                    # is opt-in for comparisons with tools that do filter on
                    # 0x2.
                    if require_proper_pair and not flag & _FLAG_PROPER_PAIR:
                        num_improper += 1
                        continue

                    name: Optional[str] = read.query_name
                    assert name
                    # @NOTE(ds): Popping the mate is a _major_ mem saver.
                    mate: Optional[pysam.AlignedSegment] = \
                        read_cache.pop(name, None)
                    if mate is None:
                        read_cache[name] = read
                    else:
                        fragments.append(Fragment(read, mate, mut_reads,
                                                  max_insert_size, min_mapq))

                progress_bar.close()
                logger.info(
                    "total reads: {}, unmapped: {:.3}%, duplicates: {:.3}%, "
                    "skipped secondary/supplementary: {:.3}%".format(
                        num_total_reads, 100*num_unmapped/num_total_reads,
                        100*num_duplicates/num_total_reads,
                        100*num_non_primary_pe/num_total_reads))
                if require_proper_pair:
                    logger.info("skipped reads without proper-pair flag: "
                                "{:.3}%".format(
                                    100*num_improper/num_total_reads))
                logger.info(
                    "{:.3}% reads left in cache (probably unpaired)".format(
                        100*len(read_cache)/num_total_reads))
        finally:
            if gc_was_enabled:
                gc.enable()

        # @NOTE(ds): Careful cleanup. We must not leak memory.
        bam_file.close()
        if vcfpath:
            vcf_file.close()

        return fragments

    @staticmethod
    def build_mutated_reads_set(
        bam_file: pysam.AlignmentFile, vcf_file: pysam.VariantFile
    ) -> set[str]:
        """
        Build a set of read names that contain mutations from VCF analysis.

        Links VCF variant records to BAM reads by checking which reads contain
        alternative alleles at variant positions. This enables identification
        of cfDNA fragments carrying specific mutations for downstream analysis.

        The function:
            - Processes all SNVs in the VCF file
            - Finds overlapping reads at each variant position
            - Checks read bases against reference and alternative alleles
            - Returns read names that contain mutations

        Args:
            bam_file: Opened BAM file containing aligned reads. Must be indexed
                and coordinate-sorted for efficient variant lookups.
            vcf_file: Opened VCF file containing variant calls. Only SNVs
                (single nucleotide variants) are processed.

        Returns:
            set[str]: Set of read names that contain alternative alleles at
            variant positions. Used to mark fragments as mutated.

        Note:
            * Only processes single nucleotide variants (SNVs)
            * Handles chromosome naming inconsistencies automatically
            * Tracks duplex sequencing support for quality assessment
              (very specific to our workflow, thus not of interest to most
              other researchers)
            * Skips reads with ambiguous bases (neither ref nor alt)

        Example:
            Build mutated reads set for fragment annotation::

                import pysam

                # Open files
                bam_file = pysam.AlignmentFile("sample.bam")
                vcf_file = pysam.VariantFile("variants.vcf")

                # Build mutated reads set
                mutated_reads = Fragment.build_mutated_reads_set(
                    bam_file, vcf_file
                )
                print(f"Found {len(mutated_reads)} mutated reads")

                # Close files
                bam_file.close()
                vcf_file.close()
        """
        logger: logging.Logger = get_logger()
        mutated_reads: set[str] = set()

        num_unknown_variants: int = 0
        num_singles: int = 0
        num_mutated_reads: int = 0
        variant: pysam.VariantRecord
        fname: bytes = vcf_file.filename
        vcf_filename: str = fname.decode()
        for variant in vcf_file:
            if variant.rlen != 1:
                logger.warn("skipping variant record of non-SNV (len={}) "
                            "in ``{}``".format(variant.rlen, vcf_filename))
                continue

            # @NOTE(ds): The documentation of ``pysam`` isn't really clear
            # about 0- and 1-based indexing. We try to be consistent and always
            # use the methods that are 0-based.
            read: pysam.AlignedSegment
            contig: str = homogenize_to_chrom_naming_convention(
                variant.contig, bam_file.header.to_dict()
            )

            try:
                genomic_position: pysam.IteratorRow = bam_file.fetch(
                    contig=contig, start=variant.start, stop=variant.stop
                )
            except ValueError as e:
                fail(f"failed to fetch {variant} from bam file: {e}")

            for read in genomic_position:
                read_positions: list[int] = \
                    read.get_reference_positions(full_length=True)

                if variant.start in read_positions:
                    read_index: int = read_positions.index(variant.start)

                    assert read.query_sequence
                    assert variant.alts

                    read_base: str = read.query_sequence[read_index]
                    if read_base in variant.alts:
                        if not is_duplex(read):
                            num_singles += 1
                        num_mutated_reads += 1
                        if read.query_name:
                            mutated_reads.add(read.query_name)
                    elif read_base != variant.ref:
                        # NOTE(ds): Read has a base that's neither a ref nor
                        # an alt allele. We _do not_ include this read in the
                        # mutated set because the mutation is not well-defined.
                        # It was probably filtered out during variant calling.
                        num_unknown_variants += 1
                else:
                    # The variant position is probably deleted from ``read``.
                    pass

        logger.info("skipped at least {} variants because read base did not "
                    "match ref nor alt allele (``{}``)".format(
                        num_unknown_variants, vcf_filename))
        logger.info("found {} mutated reads without duplex support (out of "
                    "{} mutated reads total)".format(num_singles,
                                                     num_mutated_reads))

        return mutated_reads

    @staticmethod
    def from_bams(
        filepaths: list[str], vcfpaths: Optional[list[str]],
        is_nanopore: bool = False,
        max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
        min_mapq: int = MIN_MAPQ,
        skip_supplementary: bool = False,
        require_proper_pair: bool = False,
        threads: int = 1
    ) -> "FragmentCollection":
        """
        Process multiple BAM files in parallel and collect fragments in memory.

        ``max_insert_size``, ``min_mapq``, ``skip_supplementary``,
        ``require_proper_pair`` and ``threads`` are forwarded to
        :meth:`Fragment.from_bam` per worker (via ``functools.partial``); see
        that method for their meaning. The pool starts
        ``detect_cpus() // threads`` workers (at least one), so that the
        total number of threads stays close to the number of cores.

        Warning:
            This function has significant memory overhead. Consider using
            :func:`Fragment.bams_to_frags` for large-scale processing or the
            provided Nextflow pipeline.
        """
        with PyfragManager() as mngr:
            shared_collection = mngr.FragmentCollection()  # type: ignore
            input_data: list[tuple[str, str | None]] = []

            for idx, filepath in enumerate(filepaths):
                vcfpath: Optional[str] = \
                    None if not vcfpaths else vcfpaths[idx]
                input_data.append((filepath, vcfpath))

            with Pool(processes=max(1, detect_cpus() // threads)) as pool:
                partial_task: Callable[[str, str], None] = partial(
                    task0, frags_per_bam=shared_collection,
                    is_nanopore=is_nanopore,
                    max_insert_size=max_insert_size, min_mapq=min_mapq,
                    skip_supplementary=skip_supplementary,
                    require_proper_pair=require_proper_pair,
                    threads=threads
                )
                pool.starmap(partial_task, input_data)

            return cast(
                FragmentCollection,
                shared_collection._getvalue()
            )

    @staticmethod
    def bams_to_frags(
        filepaths: list[str], vcfpaths: Optional[list[str]], out_dir: str,
        is_nanopore: bool = False,
        max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
        min_mapq: int = MIN_MAPQ,
        skip_supplementary: bool = False,
        require_proper_pair: bool = False,
        threads: int = 1
    ) -> None:
        """
        Process multiple BAM files in parallel and save fragments to .frag
        files.

        Batch processing that extracts fragments from multiple BAM files in
        parallel and writes results directly to disk as compressed .frag files.
        This approach avoids the memory overhead of :func:`Fragment.from_bams`
        by not storing all fragments in memory simultaneously. It can still be
        very expensive.

        ``max_insert_size``, ``min_mapq``, ``skip_supplementary``,
        ``require_proper_pair`` and ``threads`` are forwarded to
        :meth:`Fragment.from_bam` per worker (via ``functools.partial``); see
        that method for their meaning. The pool starts
        ``detect_cpus() // threads`` workers (at least one), so that the
        total number of threads stays close to the number of cores.

        Note:
            We use the same multiprocessing idioms as in ``from_bams``
        """
        input_data: list[tuple[str, str | None]] = []

        for idx, filepath in enumerate(filepaths):
            vcfpath: Optional[str] = \
                None if not vcfpaths else vcfpaths[idx]
            input_data.append((filepath, vcfpath))
        with Pool(processes=max(1, detect_cpus() // threads)) as pool:
            partial_task: Callable[[str, str], None] = partial(
                task1, out_dir=out_dir, is_nanopore=is_nanopore,
                max_insert_size=max_insert_size, min_mapq=min_mapq,
                skip_supplementary=skip_supplementary,
                require_proper_pair=require_proper_pair,
                threads=threads
            )
            pool.starmap(partial_task, input_data)

    @classmethod
    def create_simulated(
        cls, start_pos: int, end_pos: int, chrom: str, length: int,
        end5p: str, end3p: str, is_forward: bool = True,
        is_mutated: bool | None = None
    ) -> "Fragment":
        """
        Create a simulated Fragment without requiring ``pysam`` objects.

        Creates a Fragment object with known properties for simulation
        purposes, bypassing the normal BAM file processing pipeline. This
        method is primarily used by the simulation module to generate synthetic
        cfDNA fragments with realistic characteristics.

        Args:
            start_pos: Fragment start position (0-based genomic coordinate).
            end_pos: Fragment end position (0-based, exclusive).
            chrom: Chromosome name (e.g., "chr1", "1").
            length: Fragment length in base pairs.
            end5p: 5' end motif sequence (nucleotide string).
            end3p: 3' end motif sequence (nucleotide string).
            is_forward: Strand orientation. Default True for forward strand.
            is_mutated: Mutation status, or None if unknown.

        Returns:
            Fragment: A properly initialized Fragment object with simulated
            properties.

        Note:
            * Automatically applies quality filtering (bogus detection)
            * Bypasses BAM file dependency for simulation workflows
            * Used primarily by :mod:`pyfraglib.simulator` modules
        """
        fragment: Fragment = cls.__new__(cls)
        fragment.start_pos = start_pos
        fragment.end_pos = end_pos
        fragment.chrom = chrom
        fragment.length = length
        fragment.end5p = end5p
        fragment.end3p = end3p
        fragment.is_forward = is_forward
        fragment.is_mutated = is_mutated

        fragment.is_bogus = (
            "N" in end5p or "N" in end3p or
            chrom not in _VALID_CHROMOSOME_SET or
            length <= 0 or length >= INSERT_SIZE_UPPER_BOUND
        )

        return fragment


def task0(filepath: str, vcfpath: str | None,
          frags_per_bam: "FragmentCollection", is_nanopore: bool,
          max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
          min_mapq: int = MIN_MAPQ,
          skip_supplementary: bool = False,
          require_proper_pair: bool = False,
          threads: int = 1) -> None:
    """
    Helper function for parallel BAM file processing.

    Note:
        Constraints of multiprocessing and pickle force us to define this
        function outside of ``from_bams`` and ``bams_to_frags``. Tasks 0 and 1
        only differ in how they treat the resulting ``FragmentList``. Whereas
        t0 writes the into a shared buffer, t1 writes them to disk immediately.
        That is freeing the used memory and reducing our mem footprint.
    """
    frags: FragmentList = Fragment.from_bam(
        filepath, vcfpath, is_nanopore, max_insert_size, min_mapq,
        skip_supplementary, require_proper_pair, threads
    )
    filename: str = os.path.basename(filepath)
    name, _ = os.path.splitext(filename)
    frags_per_bam.append(name, frags)


def task1(filepath: str, vcfpath: str | None,
          out_dir: str, is_nanopore: bool,
          max_insert_size: int = INSERT_SIZE_UPPER_BOUND,
          min_mapq: int = MIN_MAPQ,
          skip_supplementary: bool = False,
          require_proper_pair: bool = False,
          threads: int = 1) -> None:
    """
    Helper function for parallel BAM file processing.
    """
    logger: logging.Logger = get_logger()

    frags: FragmentList = Fragment.from_bam(
        filepath, vcfpath, is_nanopore, max_insert_size, min_mapq,
        skip_supplementary, require_proper_pair, threads
    )
    filename: str = os.path.basename(filepath)
    name, _ = os.path.splitext(filename)

    # @NOTE(ds): We are pretty inconsistent when it comes to logging. Sometimes
    # we log in the worker functions (like we do in ``from_bam``), but
    # sometimes we log in the dispatchers, too (like below).
    logger.info("saving ``{}.frag`` to ``{}``".format(name, out_dir))
    frags.to_frag_file(name, out_dir)


@dataclass(slots=True)
class FragmentList():
    """
    Collection of Fragment objects from a single sample with analysis methods.

    A container class for managing collections of Fragment objects extracted
    from a single BAM file. Provides methods for fragment manipulation,
    analysis, and serialization to .frag files for efficient storage and reuse.

    Key Features:
        * **Fragment management**: Add, iterate, and count fragments
        * **Quality metrics**: Count bogus and mutated fragments
        * **Motif analysis**: Extract and count end motif patterns
        * **Serialization**: Save/load to compressed .frag format
        * **Interval operations**: Convert to interval trees for overlap
          queries

    Example:
        Basic fragment collection usage::

            from pyfraglib.fragment import Fragment, FragmentList

            # Create empty collection
            fragments = FragmentList()

            # Add fragments (typically from Fragment.from_bam)
            fragments.append(fragment1)
            fragments.append(fragment2)

            # Get statistics
            total = fragments.length()
            bogus = fragments.count_bogus_fragments()
            mutated = fragments.count_mutated_fragments()

            print(f"Total: {total}, Bogus: {bogus}, Mutated: {mutated}")

            # Save to file
            fragments.to_frag_file("sample", "output/")

    See Also:
        * :class:`Fragment` - Individual fragment objects
        * :class:`FragmentCollection` - Multi-sample fragment collections
        * :class:`FragFile` - Reading .frag files back into memory
    """
    __fragments: list[Fragment]

    def __init__(self) -> None:
        self.__fragments: list[Fragment] = []

    def append(self, fragment: Fragment) -> None:
        """
        Append a fragment to this list.
        """
        self.__fragments.append(fragment)

    def length(self) -> int:
        """
        Return the number of fragments in this list.
        """
        return len(self.__fragments)

    def __iter__(self) -> Generator[Fragment, None, None]:
        for fragment in self.__fragments:
            yield fragment

    def count_bogus_fragments(self) -> int:
        """
        Count the number of bogus fragments.
        """
        counter: int = 0
        for frag in self.__fragments:
            if frag.is_bogus:
                counter += 1
        return counter

    def count_mutated_fragments(self) -> int:
        """
        Count the number of mutated fragments.
        """
        counter: int = 0
        for frag in self.__fragments:
            if frag.is_mutated:
                counter += 1
        return counter

    def to_frag_file(self, name: str, out_dir: str) -> None:
        """
        Serialize this fragment list to a Parquet-backed ``.frag`` file.

        One row per fragment is written with the schema declared in
        :data:`pyfraglib.fragment.FRAG_SCHEMA`. The file is written with
        zstd compression (level 3) and default Parquet row-group sizing.

        Args:
            name: File basename without the ``.frag`` extension.
            out_dir: Directory that will contain the output file. Must
                already exist.
        """
        outfile_path: str = os.path.join(out_dir, name) + ".frag"

        n: int = len(self.__fragments)
        start_pos: list[int] = [0] * n
        end_pos: list[int] = [0] * n
        length: list[int] = [0] * n
        chrom: list[str] = [""] * n
        is_forward: list[bool] = [False] * n
        end5p: list[str] = [""] * n
        end3p: list[str] = [""] * n
        is_bogus: list[bool] = [False] * n
        is_mutated: list[Optional[bool]] = [None] * n

        i: int
        f: Fragment
        for i, f in enumerate(self.__fragments):
            start_pos[i] = f.start_pos
            end_pos[i] = f.end_pos
            length[i] = f.length
            chrom[i] = f.chrom
            is_forward[i] = f.is_forward
            end5p[i] = f.end5p
            end3p[i] = f.end3p
            is_bogus[i] = f.is_bogus
            is_mutated[i] = f.is_mutated

        table: pa.Table = pa.table(
            {
                "start_pos": start_pos,
                "end_pos": end_pos,
                "length": length,
                "chrom": chrom,
                "is_forward": is_forward,
                "end5p": end5p,
                "end3p": end3p,
                "is_bogus": is_bogus,
                "is_mutated": is_mutated,
            },
            schema=FRAG_SCHEMA,
        )
        pq.write_table(
            table, outfile_path, compression="zstd", compression_level=3,
        )

    def count_endmotifs(
        self, kmer_len: int
    ) -> tuple[defaultdict[str, int], defaultdict[str, int], int]:
        """
        Count the number of unique fragment end motifs.

        Returns the 5' and 3' motifs as well as the number of analyzed
        fragments.
        """
        motifs_5p: defaultdict[str, int] = defaultdict(int)
        motifs_3p: defaultdict[str, int] = defaultdict(int)

        num_frags: int = 0
        fragment: Fragment

        for fragment in self.__fragments:
            if fragment.is_bogus:
                continue

            num_frags += 1
            end5p, end3p = fragment.get_end_motifs(kmer_len)
            if set(end5p) != {"N"}:
                motifs_5p[end5p] += 1
                _ = motifs_3p[end5p]
            if set(end3p) != {"N"}:
                motifs_3p[end3p] += 1
                _ = motifs_5p[end3p]

        return motifs_5p, motifs_3p, num_frags

    def to_interval_table(self) -> "IntervalTable":
        """
        Convert this fragment list into an interval table.
        """
        table: IntervalTable = IntervalTable()

        for frag in self.__fragments:
            if frag.is_bogus:
                continue
            table.insert(frag)

        return table


def is_duplex(read: pysam.AlignedSegment) -> bool:
    """
    Determine whether a read has duplex support, based on an project-specific
    definition.
    """
    has_xi: bool = True
    has_xj: bool = True

    try:
        read.get_tag("XI")
    except KeyError:
        has_xi = False

    try:
        read.get_tag("XJ")
    except KeyError:
        has_xj = False

    return has_xi and has_xj


class IntervalTable():
    """
    Efficient genomic interval management using chromosome-indexed interval
    trees.

    Provides fast genomic interval operations by maintaining separate interval
    trees for each chromosome. Enables efficient overlap queries and
    intersection detection.

    Key Features:
    * **Chromosome indexing**: Separate interval trees per chromosome
    * **Efficient queries**: O(log n) overlap detection performance
    * **Fragment integration**: Direct fragment insertion and querying

    Example:
        Basic interval operations::

            from pyfraglib.fragment import IntervalTable, Fragment

            # Create interval table
            intervals = IntervalTable()

            # Insert fragments
            fragments = Fragment.from_bam("sample.bam")
            for fragment in fragments:
                if not fragment.is_bogus:
                    intervals.insert(fragment)

            # Query overlaps in a genomic window
            overlaps = intervals.get_overlaps("chr1", 1000000, 1001000)
            print(f"Found {len(overlaps)} overlapping intervals")

    Note:
        * Interval trees are created on-demand for each chromosome
        * Uses 0-based coordinates following BAM conventions

    See Also:
        * :meth:`FragmentList.to_interval_table` - Convert fragments to
                                                   intervals
    """
    def __init__(self) -> None:
        self.__table: dict[str, IntervalTree] = {}  # type: ignore

    def insert(self, fragment: Fragment) -> None:
        if fragment.chrom not in self.__table:
            self.__table[fragment.chrom] = IntervalTree()

        self.__table[fragment.chrom].addi(
            fragment.start_pos, fragment.end_pos
        )

    def get_overlaps(  # type: ignore
        self, chrom: str, win_start: int, win_end: int
    ) -> list[Interval]:
        itree: IntervalTree = self.__table[chrom]  # type: ignore
        intervals: list[Interval] = itree[win_start:win_end]  # type: ignore
        return intervals


class FragmentCollection():
    """
    Multi-sample container for FragmentList collections with batch operations.

    Dictionary-like container that manages FragmentList objects from multiple
    samples, enabling cross-sample analysis and batch processing operations.
    Typically used for studies involving multiple BAM files or comparative
    analysis workflows. Obviously very memory-intensive as soon as the number
    of samples grows larger.

    Key Features:
    * **Multi-sample management**: Store fragments from multiple samples
    * **Dictionary interface**: Access samples by name with iteration support
    * **Batch operations**: Apply operations across all samples

    Example:
        Multi-sample fragment analysis::

            from pyfraglib.fragment import Fragment, FragmentCollection

            # Load multiple samples
            bam_files = ["sample1.bam", "sample2.bam", "sample3.bam"]
            collection = Fragment.from_bams(bam_files, None)

            # Iterate through samples
            for sample_name, fragments in collection:
                print(f"Sample {sample_name}: {len(fragments)} fragments")
                print(f"Bogus: {fragments.count_bogus_fragments()}")
                print(f"Mutated: {fragments.count_mutated_fragments()}")

            # Batch save to .frag files
            collection.to_frag_files("output/")

            # Access sample names
            sample_names = collection.record_names()
            print(f"Loaded {len(sample_names)} samples: {sample_names}")

    Warning:
        Large collections can consume significant memory. Consider using
        :func:`Fragment.bams_to_frags` for memory-efficient batch processing
        or the Nextflow pipeline.

    See Also:
        * :func:`Fragment.from_bams` - Create collections from multiple BAMs
        * :func:`Fragment.bams_to_frags` - Memory-efficient batch processing
        * :class:`FragmentList` - Individual sample fragment collections
    """
    def __init__(self) -> None:
        self.__fragments_by_name: dict[str, FragmentList] = dict()

    def append(self, name: str, fragments: FragmentList) -> None:
        self.__fragments_by_name[name] = fragments

    def __iter__(self) -> Generator[tuple[str, FragmentList], None, None]:
        for name, fragments in self.__fragments_by_name.items():
            yield (name, fragments)

    def record_names(self) -> list[str]:
        return list(self.__fragments_by_name.keys())

    def to_frag_files(self, out_dir: str) -> None:
        for name, fragments in self:
            fragments.to_frag_file(name, out_dir)
