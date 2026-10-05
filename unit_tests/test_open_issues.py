"""Regression tests for the two open GTF annotation issues."""

import gffutils
import pytest

from annotator import annotate_bed
from annotator.annotator import GENE_PRIORITY, TRANSCRIPT_PRIORITY


def annotate_gtf(tmp_path, rows, gtf_format, infer_features=False):
    gtf_file = tmp_path / "reference.gtf"
    gtf_file.write_text("\n".join(rows) + "\n")
    db_file = tmp_path / "reference.db"
    gffutils.create_db(
        str(gtf_file), dbfn=str(db_file), force=True,
        keep_order=True, merge_strategy="merge", sort_attribute_values=True,
        disable_infer_genes=not infer_features,
        disable_infer_transcripts=not infer_features,
    )
    _, _, cds, features, keys = annotate_bed.create_definitions(
        str(db_file), gtf_format=gtf_format,
    )
    return annotate_bed.annotate(
        "chr1", 119, 120, "query", "0", "+", True,
        [row[:] for row in TRANSCRIPT_PRIORITY],
        [row[:] for row in GENE_PRIORITY],
        features, cds, keys,
    )


def gtf_rows(attributes, include_gene=True):
    rows = []
    if include_gene:
        rows.append(
            'chr1\ttest\tgene\t100\t200\t.\t+\t.\t'
            'gene_id "ENSG1"; gene_name "Example";'
        )
    features = (("transcript", 100, 200), ("exon", 100, 200), ("CDS", 110, 170))
    rows.extend(
        f"chr1\ttest\t{feature}\t{start}\t{end}\t.\t+\t.\t{attributes}"
        for feature, start, end in features
    )
    return rows


@pytest.mark.parametrize(
    "gtf_format,attributes,include_gene,infer_features",
    [
        pytest.param(
            "ensembl",
            'gene_id "ENSG1"; transcript_id "ENST1"; gene_name "Example"; '
            'gene_biotype "protein_coding"; transcript_biotype "protein_coding";',
            False,
            False,
            id="issue-3-ensembl-transcript-without-gene",
        ),
        pytest.param(
            "gencode",
            'gene_id "ENSG1"; transcript_id "ENST1"; gene_name "Example"; '
            'gene_type "protein_coding"; transcript_type "protein_coding";',
            True,
            True,
            id="issue-6-gencode-standard-keys-and-inference",
        ),
        pytest.param(
            "gencode",
            'gene_id "ENSG1"; transcript_id "ENST1"; gene_name "Example"; '
            'gene_biotype "protein_coding"; transcript_biotype "protein_coding";',
            True,
            False,
            id="issue-6-gencode-with-biotype-keys",
        ),
        pytest.param(
            "ensembl",
            'gene_id "ENSG1"; transcript_id "ENST1"; gene_name "Example"; '
            'gene_type "protein_coding"; transcript_type "protein_coding";',
            True,
            False,
            id="ensembl-with-gencode-type-keys",
        ),
    ],
)
def test_protein_coding_cds_with_or_without_gene_feature(
    tmp_path, gtf_format, attributes, include_gene, infer_features,
):
    result = annotate_gtf(
        tmp_path, gtf_rows(attributes, include_gene), gtf_format,
        infer_features=infer_features,
    )

    assert result[6:9] == ("ENSG1", "Example", "CDS")
