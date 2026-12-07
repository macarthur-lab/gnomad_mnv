"""Check the pipeline on the small MNV test dataset against the v4.1.1 release.

The test dataset (see ``v4/create_test_data.py``) is a release-only VDS cut down to
a few short windows, so the pipeline's adjusted genotypes should reproduce the
release's adj allele counts exactly. Pair counts are checked against a direct count
from genotypes adjusted the way the v4.1 release did (:func:`v4_release_genotypes`).
These tests read the dataset from GCS and are marked ``gcs``.
"""

import csv
from pathlib import Path

import hail as hl
import pytest
from gnomad.sample_qc.sex import adjusted_sex_ploidy_expr

from tests.conftest import TEST_MAX_DISTANCE
from v4.discover_mnv import _get_carried_alts, discover_mnv

pytestmark = pytest.mark.gcs

EXPECTED_PAIRS_PATH = Path(__file__).parent / "data" / "expected_mnv_pairs.tsv"
"""Stored MNV pairs for the test dataset, rewritten with ``--update-expected``."""

PAIR_COUNT_FIELDS = [
    "n_hethet",
    "n_homhom",
    "n_hethom",
    "n_total",
    "n_hethet_adj",
    "n_homhom_adj",
    "n_hethom_adj",
    "n_total_adj",
    "dist",
]
"""Per-pair fields compared against the stored expected pairs."""

RAW_PAIR_FIELDS = ["n_hethet", "n_homhom", "n_hethom", "n_total", "dist"]
"""Raw per-pair counts compared against the direct count."""

ADJ_PAIR_FIELDS = [
    "n_hethet_adj",
    "n_homhom_adj",
    "n_hethom_adj",
    "n_total_adj",
    "dist",
]
"""adj per-pair counts compared against the direct count."""

V4_HIGH_AB_HET_AB_CUTOFF = 0.9
"""Alt allele balance above which v4.1 counted an adj het as hom-alt.

``ab_cutoff`` of ``densify_and_prep_vds_for_freq`` in
``gnomad_qc/v4/annotations/generate_freq.py``.
"""

V4_HIGH_AB_HET_AF_CUTOFF = 0.01
"""Alt AF above which v4.1 counted high-AB hets as hom-alt.

``af_threshold`` of ``correct_for_high_ab_hets`` in the same module.
"""

N_PARTITIONS = 16
"""Partitions the variant data is split into for
:func:`test_pairs_do_not_depend_on_partitioning`."""


def count_alt_alleles(mt: hl.MatrixTable) -> hl.Table:
    """
    Count alt alleles per SNV alt from the pipeline's adjusted genotypes.

    Uses the pipeline's own carried-alt records, so the alleles are min-repped the
    same way the MNV pairs are, and uses each record's ``adj`` when it has one
    (per-alt adj) or the entry's ``adj`` otherwise.

    :param mt: Output of :func:`v4.discover_mnv.prepare_genotypes`.
    :return: Table keyed by ``(locus, alleles)`` with ``adj`` and ``raw`` structs,
        each holding ``AC``, ``homozygote_count`` (diploid only), ``AC_XY``,
        ``n_carriers`` and ``n_hom`` (diploid or haploid).
    """
    mt = mt.annotate_entries(
        _alts=hl.or_missing(
            hl.is_defined(mt.LGT) & mt.LGT.is_non_ref(),
            _get_carried_alts(mt.entry.annotate(_alleles=mt.alleles, _locus=mt.locus)),
        )
    )
    ht = mt.entries()
    ht = ht.filter(hl.is_defined(ht._alts)).explode("_alts")
    alt = ht._alts
    adj = alt.adj if "adj" in alt.dtype.fields else ht.adj
    n_copies = hl.if_else(alt.is_hom, ht.LGT.ploidy, 1)

    def _counts(keep: hl.expr.BooleanExpression) -> hl.expr.StructExpression:
        return hl.struct(
            AC=hl.agg.filter(keep, hl.agg.sum(n_copies)),
            homozygote_count=hl.agg.count_where(
                keep & alt.is_hom & (ht.LGT.ploidy == 2)
            ),
            AC_XY=hl.agg.filter(
                keep & (ht.sex_karyotype == "XY"), hl.agg.sum(n_copies)
            ),
            n_carriers=hl.agg.count_where(keep),
            n_hom=hl.agg.count_where(keep & alt.is_hom),
        )

    return ht.group_by(locus=alt.locus, alleles=alt.alleles).aggregate(
        adj=_counts(adj), raw=_counts(hl.bool(True))
    )


@pytest.fixture(scope="module")
def alt_counts(prepared_mt: hl.MatrixTable) -> hl.Table:
    """
    Per-alt adj and raw counts from the adjusted test genotypes.

    :param prepared_mt: Adjusted test genotypes fixture.
    :return: Output of :func:`count_alt_alleles`, checkpointed.
    """
    return count_alt_alleles(prepared_mt).checkpoint(
        hl.utils.new_temp_file("alt_counts", "ht")
    )


@pytest.fixture(scope="module")
def release_snvs(test_data: dict) -> hl.Table:
    """
    Release SNVs with at least one raw alt allele, with their adj and raw counts.

    :param test_data: Test dataset fixture.
    :return: Release slice keyed by ``(locus, alleles)``.
    """
    release = test_data["release"]
    xy = hl.eval(release.freq_index_dict["XY_adj"])
    release = release.filter(
        hl.is_snp(release.alleles[0], release.alleles[1]) & (release.freq[1].AC > 0)
    )
    return release.select(
        adj=hl.struct(
            AC=release.freq[0].AC,
            homozygote_count=release.freq[0].homozygote_count,
            AC_XY=release.freq[xy].AC,
        ),
        raw=hl.struct(
            AC=release.freq[1].AC, homozygote_count=release.freq[1].homozygote_count
        ),
    )


def _mismatches(
    alt_counts: hl.Table, release_snvs: hl.Table, group: str, fields: list
) -> list:
    """
    Collect alts whose pipeline counts differ from the release's.

    Only alts in both Tables are compared; the coverage tests check the rest.

    :param alt_counts: Output of :func:`count_alt_alleles`.
    :param release_snvs: Output of the ``release_snvs`` fixture.
    :param group: ``"adj"`` or ``"raw"``.
    :param fields: Count fields to compare.
    :return: Rows with both sets of counts, for alts where any field differs.
    """
    ours = alt_counts[release_snvs.key][group]
    theirs = release_snvs[group]
    ht = release_snvs.select(ours=ours.select(*fields), release=theirs.select(*fields))
    ht = ht.filter(
        hl.is_defined(ht.ours) & hl.any([ht.ours[f] != ht.release[f] for f in fields])
    )
    return ht.collect()


def test_every_release_snv_is_counted(
    alt_counts: hl.Table, release_snvs: hl.Table
) -> None:
    """Every release SNV with a raw alt allele shows up in the pipeline's counts."""
    missing = release_snvs.anti_join(alt_counts)
    assert missing.count() == 0, missing.take(5)


def test_extra_alts_are_at_lowqual_sites(
    alt_counts: hl.Table, release_snvs: hl.Table, test_data: dict
) -> None:
    """
    Alts the release doesn't have come from sites with an AS_lowqual alt.

    The pipeline keeps every alt at a site that isn't entirely AS_lowqual; the
    release drops the lowqual ones (see gnomad_production#2333).
    """
    info = test_data["info"]
    lowqual_loci = info.filter(hl.any(info.AS_lowqual)).key_by("locus").select()
    extra = alt_counts.anti_join(release_snvs)
    extra = extra.filter(hl.is_missing(lowqual_loci[extra.locus]))
    assert extra.count() == 0, extra.take(5)


def test_adj_alt_counts_match_release(
    alt_counts: hl.Table, release_snvs: hl.Table
) -> None:
    """
    Every release SNV's adj AC, hom count and XY AC equal the pipeline's.

    The phased alt-first hets here only match on gnomad_methods < 0.9.1 until
    gnomad_production#2300 pins the v4.1 allele-balance reading.
    """
    bad = _mismatches(
        alt_counts, release_snvs, "adj", ["AC", "homozygote_count", "AC_XY"]
    )
    assert not bad, f"{len(bad)} alts differ, e.g. {bad[:5]}"


@pytest.mark.xfail(
    strict=True,
    reason="needs the v4.1-matching hotfix order (gnomad_production#2300)",
)
def test_raw_alt_counts_match_release(
    alt_counts: hl.Table, release_snvs: hl.Table
) -> None:
    """
    Every release SNV's raw AC and hom count equal the pipeline's.

    Raw counts are where the hotfix order shows: v4 exomes only hotfixed calls
    that pass adj, so a high-AB het failing adj stays a het in the release.
    """
    bad = _mismatches(alt_counts, release_snvs, "raw", ["AC", "homozygote_count"])
    assert not bad, f"{len(bad)} alts differ, e.g. {bad[:5]}"


def test_pairs_are_within_max_distance(mnv_ht: hl.Table) -> None:
    """Every pair is 1 to :data:`TEST_MAX_DISTANCE` bp apart."""
    bad = mnv_ht.filter((mnv_ht.dist < 1) | (mnv_ht.dist > TEST_MAX_DISTANCE))
    assert bad.count() == 0


def test_every_pair_class_is_present(mnv_ht: hl.Table) -> None:
    """The test data contains adj het-het, hom-hom and het-hom pairs at 1, 2 and 3+ bp."""
    found = mnv_ht.aggregate(
        hl.struct(
            hethet=hl.agg.any(mnv_ht.n_hethet_adj > 0),
            homhom=hl.agg.any(mnv_ht.n_homhom_adj > 0),
            hethom=hl.agg.any(mnv_ht.n_hethom_adj > 0),
            dist_1=hl.agg.any(mnv_ht.dist == 1),
            dist_2=hl.agg.any(mnv_ht.dist == 2),
            dist_3_plus=hl.agg.any(mnv_ht.dist >= 3),
        )
    )
    assert all(found.values()), found


def test_pair_counts_fit_alt_counts(mnv_ht: hl.Table, alt_counts: hl.Table) -> None:
    """No pair has more adj carriers, or hom-hom carriers, than either of its alts."""
    cur = alt_counts[mnv_ht.locus, mnv_ht.alleles].adj
    prev = alt_counts[mnv_ht.prev_locus, mnv_ht.prev_alleles].adj
    bad = mnv_ht.filter(
        (mnv_ht.n_total_adj > hl.min(cur.n_carriers, prev.n_carriers))
        | (mnv_ht.n_homhom_adj > hl.min(cur.n_hom, prev.n_hom))
    )
    assert bad.count() == 0, bad.take(5)


def test_pairs_match_expected(mnv_ht: hl.Table, request: pytest.FixtureRequest) -> None:
    """The MNV pairs equal the stored expected pairs (``--update-expected`` rewrites)."""
    rows = [
        {
            "locus": str(r.locus),
            "alleles": ",".join(r.alleles),
            "prev_locus": str(r.prev_locus),
            "prev_alleles": ",".join(r.prev_alleles),
            **{f: str(r[f]) for f in PAIR_COUNT_FIELDS},
        }
        for r in mnv_ht.collect()
    ]
    if request.config.getoption("--update-expected"):
        EXPECTED_PAIRS_PATH.parent.mkdir(exist_ok=True)
        with EXPECTED_PAIRS_PATH.open("w", newline="") as f:
            writer = csv.DictWriter(
                f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(rows)
        pytest.skip(f"Rewrote {EXPECTED_PAIRS_PATH}.")
    with EXPECTED_PAIRS_PATH.open() as f:
        expected = list(csv.DictReader(f, delimiter="\t"))
    assert rows == expected


def v4_adj_expr(
    gt: hl.expr.CallExpression,
    gq: hl.expr.Int32Expression,
    dp: hl.expr.Int32Expression,
    ad: hl.expr.ArrayNumericExpression,
) -> hl.expr.BooleanExpression:
    """
    Get adj the way the v4.1 exome release computed it.

    The same as ``get_adj_expr`` in gnomad_methods before 0.9.1, written out so the
    check doesn't depend on the installed version. Its het allele balance reads
    ``AD[GT[1]]``, which for a phased alt-first call (``1|0``) is the ref depth
    rather than the alt's (gnomad_production#2290). That is a bug, but the v4.1
    frequencies were computed with it, so the MNV counts have to use it too
    (gnomad_production#2300).

    :param gt: Split, sex-ploidy-adjusted call.
    :param gq: Genotype quality.
    :param dp: Read depth.
    :param ad: Split allele depths (``[non-alt, alt]``).
    :return: Whether the call passes adj.
    """
    het_ab = (
        hl.case()
        .when(~gt.is_het(), True)
        .when(gt.is_het_ref(), ad[gt[1]] / dp >= 0.2)
        .default((ad[gt[0]] / dp >= 0.2) & (ad[gt[1]] / dp >= 0.2))
    )
    return (gq >= 20) & hl.if_else(gt.is_haploid(), dp >= 5, dp >= 10) & het_ab


def v4_release_genotypes(test_data: dict) -> hl.MatrixTable:
    """
    Adjust the test genotypes the way the v4.1 exome release did.

    Written separately from the pipeline, following
    ``gnomad_qc/v4/annotations/generate_freq.py``: flag het-non-ref calls, split
    multiallelics (dropping alts whose locus moves on min-rep), apply sex ploidy,
    annotate adj (:func:`v4_adj_expr`), then count a het as hom-alt if it passes adj,
    isn't het-non-ref, its sample wasn't called with the fixed hom-alt model, its
    alt allele balance (``AD[1] / DP``) is over 0.9 and the alt's adj AF is over 1%
    (``high_ab_het`` and ``correct_for_high_ab_hets``). v4 tested the AF before
    adding the hotfixed calls; the release AF is over 1% exactly when that was, since
    the correction only applied above 1% and only adds alt alleles. Sites whose every
    alt is AS_lowqual are dropped first, as the pipeline does.

    .. note::

        v4.1 applied sex ploidy before the hotfix, so an XY high-AB het on non-PAR X
        was set missing rather than made hemizygous, and it hotfixed only adj calls.
        The correct order is hotfix, sex ploidy, adj (gnomad_production#1243). v4.1
        is matched here because the MNV counts have to agree with its frequencies
        (gnomad_production#2300).

    :param test_data: Test dataset fixture.
    :return: Split variant data with adjusted ``GT``, ``PGT``, ``PID`` and ``adj``.
    """
    mt = test_data["vds"].variant_data
    lowqual = test_data["info"][mt.row_key].AS_lowqual
    mt = mt.filter_rows(~hl.coalesce(hl.all(lowqual), False))
    meta = test_data["meta"][mt.col_key]
    mt = mt.select_cols(
        sex_karyotype=meta.sex_imputation.sex_karyotype,
        fixed_homalt_model=meta.project_meta.fixed_homalt_model,
    )
    mt = mt.select_entries(
        "LGT",
        "LPGT",
        "PID",
        "LA",
        "LAD",
        "DP",
        "GQ",
        _het_non_ref=mt.LGT.is_het_non_ref(),
    )
    mt = hl.experimental.sparse_split_multi(mt, filter_changed_loci=True)
    mt = mt.filter_rows(hl.is_snp(mt.alleles[0], mt.alleles[1]))
    gt = adjusted_sex_ploidy_expr(mt.locus, mt.GT, mt.sex_karyotype)
    adj = v4_adj_expr(gt, mt.GQ, mt.DP, mt.AD)
    af = test_data["release"][mt.row_key].freq[0].AF
    high_ab_het = (
        gt.is_het_ref()
        & adj
        & ~mt._het_non_ref
        & ~mt.fixed_homalt_model
        & (mt.AD[1] / mt.DP > V4_HIGH_AB_HET_AB_CUTOFF)
        & (af > V4_HIGH_AB_HET_AF_CUTOFF)
    )
    return mt.select_entries(
        "PGT",
        "PID",
        GT=hl.if_else(high_ab_het, hl.call(1, 1), gt, missing_false=True),
        adj=adj,
    )


def count_pairs_directly(mt: hl.MatrixTable, max_distance: int) -> hl.Table:
    """
    Count MNV pairs by comparing every two calls in each sample, without the scan.

    Collects each sample's non-ref SNV calls and pairs every two on the same contig 1
    to ``max_distance`` bp apart. A pair is het-het if both calls are het, phased into
    the same phase set (``PID``) and carry their alts on the same haplotype; hom-hom
    if both are hom (hemizygous included); het-hom if exactly one is. Other pairs are
    dropped. A pair is adj if both calls are.

    :param mt: Output of :func:`v4_release_genotypes`.
    :param max_distance: Maximum distance in bp between the two SNVs.
    :return: Table with the key, ``n_*`` counts and ``dist`` of
        :func:`v4.discover_mnv.discover_mnv`'s output.
    """
    mt = mt.filter_entries(hl.is_defined(mt.GT) & mt.GT.is_non_ref())
    ht = mt.entries()
    call = hl.struct(
        locus=ht.locus,
        alleles=ht.alleles,
        is_hom=ht.GT.is_hom_var(),
        hap=hl.or_missing(
            ht.PGT.phased, hl.range(ht.PGT.ploidy).find(lambda h: ht.PGT[h] == 1)
        ),
        PID=ht.PID,
        adj=ht.adj,
    )
    ht = ht.group_by(ht.s).aggregate(
        calls=hl.sorted(hl.agg.collect(call), key=lambda c: c.locus)
    )
    calls = ht.calls
    pairs = hl.range(hl.len(calls)).flatmap(
        lambda j: hl.range(j).map(lambda i: hl.struct(prev=calls[i], cur=calls[j]))
    )
    pairs = pairs.filter(
        lambda p: (p.prev.locus.contig == p.cur.locus.contig)
        & (p.cur.locus.position - p.prev.locus.position >= 1)
        & (p.cur.locus.position - p.prev.locus.position <= max_distance)
    )
    ht = ht.select(pair=pairs).explode("pair")
    prev, cur = ht.pair.prev, ht.pair.cur
    ht = ht.select(
        locus=cur.locus,
        alleles=cur.alleles,
        prev_locus=prev.locus,
        prev_alleles=prev.alleles,
        is_hethet=hl.coalesce(
            ~prev.is_hom & ~cur.is_hom & (prev.PID == cur.PID) & (prev.hap == cur.hap),
            False,
        ),
        is_homhom=prev.is_hom & cur.is_hom,
        is_hethom=prev.is_hom != cur.is_hom,
        adj=prev.adj & cur.adj,
    )
    ht = ht.filter(ht.is_hethet | ht.is_homhom | ht.is_hethom)
    ht = ht.group_by("locus", "alleles", "prev_locus", "prev_alleles").aggregate(
        n_hethet=hl.agg.count_where(ht.is_hethet),
        n_homhom=hl.agg.count_where(ht.is_homhom),
        n_hethom=hl.agg.count_where(ht.is_hethom),
        n_total=hl.agg.count(),
        n_hethet_adj=hl.agg.count_where(ht.is_hethet & ht.adj),
        n_homhom_adj=hl.agg.count_where(ht.is_homhom & ht.adj),
        n_hethom_adj=hl.agg.count_where(ht.is_hethom & ht.adj),
        n_total_adj=hl.agg.count_where(ht.adj),
    )
    return ht.annotate(dist=ht.locus.position - ht.prev_locus.position)


@pytest.fixture(scope="module")
def direct_pairs(test_data: dict) -> hl.Table:
    """
    MNV pairs counted directly from genotypes adjusted the way v4.1 did.

    :param test_data: Test dataset fixture.
    :return: Output of :func:`count_pairs_directly`, checkpointed.
    """
    ht = count_pairs_directly(v4_release_genotypes(test_data), TEST_MAX_DISTANCE)
    return ht.checkpoint(hl.utils.new_temp_file("direct_pairs", "ht"))


def _pair_differences(
    mnv_ht: hl.Table, direct_pairs: hl.Table, fields: list, adj_only: bool
) -> dict:
    """
    Collect the pairs whose counts differ between the pipeline and the direct count.

    :param mnv_ht: Pipeline output.
    :param direct_pairs: Output of the ``direct_pairs`` fixture.
    :param fields: Fields to compare.
    :param adj_only: Whether to compare only pairs with an adj carrier in either.
    :return: Dict from pair to (pipeline, direct) values, for pairs that differ.
    """

    def _collect(ht: hl.Table) -> dict:
        if adj_only:
            ht = ht.filter(ht.n_total_adj > 0)
        return {
            (
                str(r.prev_locus),
                tuple(r.prev_alleles),
                str(r.locus),
                tuple(r.alleles),
            ): (tuple(r[f] for f in fields))
            for r in ht.select(*fields).collect()
        }

    ours, theirs = _collect(mnv_ht), _collect(direct_pairs)
    return {
        k: (ours.get(k), theirs.get(k))
        for k in ours.keys() | theirs.keys()
        if ours.get(k) != theirs.get(k)
    }


def test_adj_pair_counts_match_direct_count(
    mnv_ht: hl.Table, direct_pairs: hl.Table
) -> None:
    """Every pair's adj counts equal a direct count from v4.1-adjusted genotypes."""
    diff = _pair_differences(mnv_ht, direct_pairs, ADJ_PAIR_FIELDS, adj_only=True)
    assert not diff, f"{len(diff)} pairs differ (pipeline, direct): {diff}"


def test_raw_pair_counts_match_direct_count(
    mnv_ht: hl.Table, direct_pairs: hl.Table
) -> None:
    """
    Every pair's raw counts equal a direct count from v4.1-adjusted genotypes.

    Raw counts are where the hotfix order shows, but in the test data none of the
    calls the two orders treat differently (see
    :func:`test_raw_alt_counts_match_release`) has another call within 10 bp in the
    same sample, so this passes before gnomad_production#2300. The pair-level
    hotfix-order cases are in ``tests/test_genotypes.py``.
    """
    diff = _pair_differences(mnv_ht, direct_pairs, RAW_PAIR_FIELDS, adj_only=False)
    assert not diff, f"{len(diff)} pairs differ (pipeline, direct): {diff}"


@pytest.fixture(scope="module")
def mnv_ht_many_partitions(test_data: dict) -> hl.Table:
    """
    Run :func:`discover_mnv` with the variant data split into :data:`N_PARTITIONS`.

    The stored test VDS is one partition, so the other tests never carry the scan's
    window from one partition into the next.

    :param test_data: Test dataset fixture.
    :return: MNV pair Table, checkpointed.
    """
    vds = test_data["vds"]
    variant_data = vds.variant_data.repartition(N_PARTITIONS)
    assert variant_data.n_partitions() == N_PARTITIONS
    ht = discover_mnv(
        hl.vds.VariantDataset(vds.reference_data, variant_data),
        test_data["release"],
        test_data["info"],
        test_data["meta"],
        max_distance=TEST_MAX_DISTANCE,
    )
    return ht.checkpoint(hl.utils.new_temp_file("mnv_pairs_partitioned", "ht"))


def test_pairs_do_not_depend_on_partitioning(
    mnv_ht: hl.Table, mnv_ht_many_partitions: hl.Table
) -> None:
    """Splitting the variant data into many partitions gives the same pairs."""
    assert mnv_ht_many_partitions.collect() == mnv_ht.collect()
