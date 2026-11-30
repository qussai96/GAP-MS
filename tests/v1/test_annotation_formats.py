"""One gene must give one model, whatever format and stop-codon convention describes it."""
import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest

from gapms_v1.cli import main as cli_main
from gapms_v1.consensus_engine import ordered_gff3, consensus_proteins
from gapms_v1.models import load_models
from gapms_v1.orf_projection import convert_transdecoder_to_genome_gtf
from test_mapping import dna, table

# Long enough for the consensus engine to select the model.
PROTEIN = 'MAPEPTIDEACDEFGHILNQSTVWYAAGG'+'DLVNQETSAWFGHYICPMLE'*6+'KSAEDGTWVFNQ'
CDS = dna(PROTEIN+'*')
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
A, B, INTRON = 120, 120+60, 40                 # exon 1 is 60 nt of CDS
SPLICED = CDS[:60]+'GT'+'C'*(INTRON-4)+'AG'+CDS[60:]
END = A+len(SPLICED)
SEQUENCE = 'C'*A+SPLICED+'C'*120
EXONS = [(A, B), (B+INTRON, END)]


def row(feature, a, b, text, phase='.', strand='+', chrom='chr1'):
    return f'{chrom}\tx\t{feature}\t{a+1}\t{b}\t.\t{strand}\t{phase}\t{text}\n'


def load(tmp_path, text, sequence=SEQUENCE, name='a.gff', infer=True, report=None, code=1, **kw):
    genome = tmp_path/'g.fa'
    if not genome.exists():
        genome.write_text('>chr1\n'+sequence+'\n');pysam.faidx(str(genome))
    path = tmp_path/name
    if isinstance(text, bytes):path.write_bytes(text)
    else:path.write_text(text)
    with pysam.FastaFile(str(genome)) as ref:
        return load_models(path, 'S', ref, dict(zip(ref.references, ref.lengths)), code, infer_stops=infer, report=report, **kw)


def gtf(stop_inside, stop_row, exon_with_stop=True, at='gene_id "g"; transcript_id "t";'):
    last = END if stop_inside else END-3
    text = row('exon', *EXONS[0], at)+row('exon', EXONS[1][0], END if exon_with_stop else END-3, at)
    text += row('CDS', *EXONS[0], at, 0)+row('CDS', EXONS[1][0], last, at, 0)
    return text+(row('stop_codon', END-3, END, at, 0) if stop_row else '')


def check(models):
    model, = [m for m in models if m.cds]
    assert model.cds == EXONS and model.protein == PROTEIN and model.issues == []
    assert model.complete_start and model.complete_stop and (not model.exons or model.exons[-1][1] >= END)
    return model


NCBI = '##gff-version 3\n'+row('region', 0, 400, 'ID=chr1;Dbxref=taxon:1')+row('gene', A, END, 'ID=gene-X;gene=X')+ \
    row('mRNA', A, END, 'ID=rna-NM_1.1;Parent=gene-X;transcript_id=NM_1.1')+ \
    ''.join(row('exon', a, b, f'ID=exon-NM_1.1-{i};Parent=rna-NM_1.1;transcript_id=NM_1.1') for i, (a, b) in enumerate(EXONS))+ \
    ''.join(row('CDS', a, b, 'ID=cds-NP_1.1;Parent=rna-NM_1.1;protein_id=NP_1.1', 0) for a, b in EXONS)
FORMATS = {
    'ncbi_gff3': NCBI,
    'ensembl_gff3': row('mRNA', A, END, 'ID=transcript:T1;Parent=gene:G1;transcript_id=T1')+''.join(
        row('exon', a, b, 'Parent=transcript:T1;Name=E1;exon_id=E1') for a, b in EXONS)+''.join(
        row('CDS', a, b, 'ID=CDS:P1;Parent=transcript:T1;protein_id=P1', 0) for a, b in EXONS),
    'tair_gff3_protein_parent': row('gene', A, END, 'ID=AT1')+row('mRNA', A, END, 'ID=AT1.1;Parent=AT1')+
        row('protein', A, END, 'ID=AT1.1-Protein;Derives_from=AT1.1')+''.join(
        row('exon', a, b, 'Parent=AT1.1')+row('CDS', a, b, 'Parent=AT1.1,AT1.1-Protein;', 0) for a, b in EXONS),
    'cds_of_protein_only': row('mRNA', A, END, 'ID=m;Parent=g')+row('polypeptide', A, END, 'ID=p;Derives_from=m')+''.join(
        row('exon', a, b, 'Parent=m')+row('CDS', a, b, 'Parent=p', 0) for a, b in EXONS),
    'gff3_spaced_equals': ''.join(row('exon', a, b, 'ID = e; Parent = t')+row('CDS', a, b, 'ID = c; Parent = t', 0) for a, b in EXONS),
    'cds_below_gene': row('gene', A, END, 'ID=g')+''.join(row('CDS', a, b, 'ID=c;Parent=g;protein_id=P', 0) for a, b in EXONS),
    'parentless_cds_id': ''.join(row('CDS', a, b, 'ID=orf_1;product=x', 0) for a, b in EXONS),
    'jgi_gff2': ''.join(row('exon', a, b, 'name "fg.1"; transcriptId 77')+row('CDS', a, b, f'name "fg.1"; proteinId 12; exonNumber {i}', 0)
        for i, (a, b) in enumerate(EXONS)),
    'braker_bare_labels': row('gene', A, END, 'g1')+row('transcript', A, END, 'g1.t1')+''.join(
        row('CDS', a, b, 'transcript_id "g1.t1"; gene_id "g1";', 0)+row('exon', a, b, 'transcript_id "g1.t1"; gene_id "g1";') for a, b in EXONS),
    'bare_only': ''.join(row('CDS', a, b, 'g1.t1', 0) for a, b in EXONS),
    'gtf_stop_inside': gtf(True, False),
    'gtf_stop_inside_and_row': gtf(True, True),
    'gtf22_stop_outside': gtf(False, True),
    'gtf_stop_outside_exon_too': gtf(False, True, exon_with_stop=False),
    'stop_outside_without_row': gtf(False, False),
    'stop_outside_without_row_exon_too': gtf(False, False, exon_with_stop=False),
    'genemark_cds_only': ''.join(row('CDS', a, b-3*(i == 1), 'gene_id "g"; transcript_id "t";', 0) for i, (a, b) in enumerate(EXONS))
        +row('stop_codon', END-3, END, 'gene_id "g"; transcript_id "t";', 0),
    'gff3_stop_outside': ''.join(row('CDS', a, b-3*(i == 1), 'Parent=t', 0) for i, (a, b) in enumerate(EXONS))+row('stop_codon', END-3, END, 'Parent=t', 0),
    'utr_and_cds_without_exon_rows': row('five_prime_UTR', A-30, A, 'Parent=t')+''.join(row('CDS', a, b, 'Parent=t', 0) for a, b in EXONS)
        +row('three_prime_UTR', END, END+30, 'Parent=t'),
    'exon_rows_cover_only_part': row('exon', A-30, B, 'Parent=t')+''.join(row('CDS', a, b, 'Parent=t', 0) for a, b in EXONS),
    'no_phase_column': ''.join(row('CDS', a, b, 'Parent=t', '.') for a, b in EXONS),
    'all_phases_wrong_but_open_frame': ''.join(row('CDS', a, b, 'Parent=t', i) for i, (a, b) in enumerate(EXONS)),
    'crlf': gtf(False, True).replace('\n', '\r\n'),
    'trailing_tabs_and_track_line': 'track name=x\n'+gtf(False, True).replace('\n', '\t\n'),
    'mixed_case_features': gtf(False, True).replace('\tCDS\t', '\tcds\t').replace('\texon\t', '\tExon\t'),
    'embedded_fasta': gtf(True, False)+'##FASTA\n>chr1\nACGT\n',
}


@pytest.mark.parametrize('name', sorted(FORMATS))
def test_every_format_gives_the_same_single_model(tmp_path, name):
    models = load(tmp_path, FORMATS[name])
    assert len(models) == 1
    check(models)
    genes = {'ncbi_gff3': 'gene-X', 'ensembl_gff3': 'gene:G1', 'braker_bare_labels': 'g1', 'tair_gff3_protein_parent': 'AT1'}
    if name in genes:assert models[0].gene == genes[name]


def test_compression_and_byte_order_mark_are_recognised_by_content(tmp_path):
    check(load(tmp_path, gzip.compress(FORMATS['ncbi_gff3'].encode()), name='a.gff3'))
    check(load(tmp_path, b'\xef\xbb\xbf'+FORMATS['gtf22_stop_outside'].encode(), name='b.gtf'))


def test_ncbi_isoforms_stay_separate(tmp_path):
    text = NCBI+row('mRNA', A, END, 'ID=rna-NM_2.1;Parent=gene-X;transcript_id=NM_2.1')+row('exon', A, END, 'ID=e;Parent=rna-NM_2.1;transcript_id=NM_2.1') \
        +row('CDS', A, B, 'ID=cds-NP_2.1;Parent=rna-NM_2.1;protein_id=NP_2.1', 0)
    models = load(tmp_path, text)
    assert {m.original_id for m in models} == {'rna-NM_1.1', 'rna-NM_2.1'} and {m.gene for m in models} == {'gene-X'}


def test_several_proteins_below_one_gene_are_separate(tmp_path):
    text = row('gene', A, END, 'ID=g')+''.join(row('CDS', a, b, 'ID=c1;Parent=g;protein_id=P1', 0) for a, b in EXONS) \
        +row('CDS', A, B, 'ID=c2;Parent=g;protein_id=P2', 0)
    assert sorted(len(m.cds) for m in load(tmp_path, text)) == [1, 2]


def test_gene_and_transcript_with_one_name_in_gtf(tmp_path):
    at = 'gene_id "x"; transcript_id "x";'
    text = row('gene', A, END, 'gene_id "x";')+row('transcript', A, END, at)+''.join(row('CDS', a, b, at, 0) for a, b in EXONS)
    check(load(tmp_path, text))


def test_reused_transcript_id_on_one_strand_is_split_by_its_transcript_rows(tmp_path):
    sequence = SEQUENCE+SEQUENCE
    n = len(SEQUENCE);at = 'gene_id "g"; transcript_id "t";'
    text = ''.join(row('transcript', A+k, END+k, at)+''.join(row('CDS', a+k, b+k, at, 0) for a, b in EXONS) for k in (0, n))
    models = load(tmp_path, text, sequence)
    assert len(models) == 2 and all(m.protein == PROTEIN for m in models)


# --- stop codons ---------------------------------------------------------------

def reverse(sequence):return sequence.translate(COMPLEMENT)[::-1]


@pytest.mark.parametrize('strand', '+-')
@pytest.mark.parametrize('rows', [True, False])
@pytest.mark.parametrize('cut', [1, 2, 3])
def test_stop_codon_interrupted_by_an_intron(tmp_path, strand, rows, cut):
    # `cut` nucleotides of the CDS+stop stay in the first exon beyond the last sense codon.
    body = CDS[:-3];stop = CDS[-3:];left = body+stop[:cut % 3];right = stop[cut % 3:]
    spliced = left+'GT'+'C'*26+'AG'+right+'G'*30
    sequence = 'C'*60+spliced+'C'*60;n = len(sequence)
    e1 = (60, 60+len(left));e2 = (e1[1]+30, e1[1]+30+len(right)+30)
    cds = [(60, 60+len(body))]
    stops = [(e1[1]-cut % 3, e1[1])]*(cut % 3 > 0)+[(e2[0], e2[0]+len(right))]
    flip = (lambda i: (n-i[1], n-i[0])) if strand == '-' else (lambda i: i)
    at = 'gene_id "g"; transcript_id "t";'
    text = ''.join(row('exon', *flip(e), at, strand=strand) for e in (e1, e2))+''.join(row('CDS', *flip(c), at, 0, strand) for c in cds)
    if rows:text += ''.join(row('stop_codon', *flip(s), at, 0, strand) for s in stops)
    model, = load(tmp_path, text, reverse(sequence) if strand == '-' else sequence)
    assert model.complete_stop and model.protein == PROTEIN and model.issues == []
    assert len(model.cds) == 2 and sum(b-a for a, b in model.cds) == len(CDS)
    assert model.phases[model.cds[-1 if strand == '+' else 0]] == str((-(len(left))) % 3)
    assert len(model.exons) == 2


def test_stop_is_not_invented(tmp_path):
    # Next codon is not a stop; transcript ends inside the codon; contig ends; frame is broken.
    sequence = 'C'*30+CDS[:-3]+'GCC'*10
    at = 'gene_id "g"; transcript_id "t";'
    model, = load(tmp_path, row('CDS', 30, 30+len(CDS)-3, at, 0), sequence)
    assert not model.complete_stop and model.protein == PROTEIN and model.cds == [(30, 30+len(CDS)-3)]


@pytest.mark.parametrize('case', ['exon_ends_inside', 'contig_end', 'frame'])
def test_unreadable_next_codon_leaves_the_model_alone(tmp_path, case):
    at = 'gene_id "g"; transcript_id "t";'
    sequence = 'C'*30+CDS+('' if case == 'contig_end' else 'C'*30)
    end = 30+len(CDS)-3
    if case == 'contig_end':sequence = sequence[:-1]
    text = row('CDS', 30, end-(case == 'frame'), at, 0)
    if case == 'exon_ends_inside':text += row('exon', 30, end+2, at)
    model, = load(tmp_path, text, sequence)
    assert not model.complete_stop and model.cds[0][1] == end-(case == 'frame')


def test_stop_row_that_is_no_stop_codon_is_not_added(tmp_path):
    at = 'gene_id "g"; transcript_id "t";';sequence = 'C'*30+CDS[:-3]+'GCC'*10;end = 30+len(CDS)-3
    model, = load(tmp_path, row('CDS', 30, end, at, 0)+row('stop_codon', end, end+3, at, 0), sequence)
    assert not model.complete_stop and model.cds == [(30, end)]


def test_stop_follows_the_genetic_code(tmp_path):
    at = 'gene_id "g"; transcript_id "t";';sequence = 'C'*30+CDS[:-3]+'TGA'+'C'*30;end = 30+len(CDS)-3
    text = row('CDS', 30, end, at, 0)
    assert load(tmp_path, text, sequence)[0].complete_stop
    assert not load(tmp_path, text, sequence, name='b.gtf', code=4)[0].complete_stop


def test_reconstructed_orfs_are_not_extended(tmp_path):
    model, = load(tmp_path, row('CDS', A, END-3, 'gene_id "g"; transcript_id "t";', 0), infer=False)
    assert not model.complete_stop and model.cds == [(A, END-3)]


def test_annotated_selenocysteine_is_not_an_internal_stop(tmp_path):
    codons = [CDS[i:i+3] for i in range(0, len(CDS), 3)];codons[10] = 'TGA';cds = ''.join(codons)
    sequence = 'C'*30+cds+'C'*30;at = 'gene_id "g"; transcript_id "t";';site = (60, 63)
    base = row('CDS', 30, 30+len(cds), at, 0)
    plain, = load(tmp_path, base, sequence)
    assert 'internal_stop' in plain.issues and '*' in plain.protein
    ens, = load(tmp_path, base+row('Selenocysteine', *site, at), sequence, name='b.gtf')
    ncbi, = load(tmp_path, row('CDS', 30, 30+len(cds), 'ID=c;Parent=t;transl_except=(pos:61..63%2Caa:Sec)', 0), sequence, name='c.gff3')
    for model in (ens, ncbi):
        assert model.issues == [] and model.protein[10] == 'U' and model.complete_stop


# --- unusable transcripts never cost the rest of the file -------------------------

GOOD = ''.join(row('CDS', a, b, 'Parent=good', 0) for a, b in EXONS)


@pytest.mark.parametrize('bad,reason', [
    (row('CDS', 10, 40, 'Parent=bad', 0, chrom='chr9'), 'contig_not_in_assembly'),
    (row('CDS', 10, 9999, 'Parent=bad', 0), 'feature_outside_contig'),
    (row('CDS', 10, 40, 'Parent=bad', 0, strand='?'), 'no_strand'),
    (row('CDS', 10, 40, 'Parent=bad', 0)+row('CDS', 60, 90, 'Parent=bad', 0, strand='.'), 'no_strand'),
])
def test_unusable_transcript_is_skipped_and_reported(tmp_path, bad, reason):
    report = []
    check(load(tmp_path, GOOD+bad, report=report))
    assert [(r['transcript_id'], r['reason']) for r in report if r['status'] == 'skipped'][0] == ('bad', reason)


def test_wrong_assembly_is_an_error(tmp_path):
    with pytest.raises(ValueError, match='different sequence names'):
        load(tmp_path, row('CDS', 10, 40, 'Parent=bad', 0, chrom='1'))
    with pytest.raises(ValueError, match='another assembly'):
        load(tmp_path, GOOD+''.join(row('CDS', 10, 9999, f'Parent=b{i}', 0) for i in range(20)), name='b.gff')
    with pytest.raises(ValueError, match='transcript identity'):
        load(tmp_path, row('CDS', 10, 40, 'note "x"', 0), name='c.gff')
    with pytest.raises(ValueError, match='b.gff:1: expected 9'):
        load(tmp_path, 'chr1 x CDS 1 30 . + 0 t\n', name='b.gff')


def test_overlapping_cds_is_kept_for_annotation_but_not_for_consensus(tmp_path):
    first = dna('MAPEPTIDEACDEFGHILK');second = dna('SAEDGTWVFNQ*')
    # The last base of `first` is also read as the first base of the next codon.
    second = first[-1]+second[1:]
    genome = 'C'*30+first+second[1:]+'C'*60;k = 30+len(first)
    slip = row('CDS', 30, k, 'ID=c;Parent=slip', 0)+row('CDS', k-1, k-1+len(second), 'ID=c;Parent=slip', 0)
    ok = row('CDS', 30, k, 'Parent=ok', 0)
    report = []
    models = {m.original_id: m for m in load(tmp_path, slip+ok, genome, report=report)}
    assert set(models) == {'slip', 'ok'}
    model = models['slip']
    assert model.issues == ['overlapping_CDS_ribosomal_slippage'] and model.protein.startswith('MAPEPTIDEACDEFGHILK')
    assert model.protein.endswith('AEDGTWVFNQ') and model.complete_stop
    assert [r['reason'] for r in report if r['status'] == 'kept_as_annotation_only'] == ['overlapping_CDS_ribosomal_slippage']


# --- whole runs --------------------------------------------------------------------

def run(tmp_path, annotations, peptides, sequence=SEQUENCE, name='out', extra=()):
    genome = tmp_path/'g.fa'
    genome.write_text('>chr1\n'+sequence+'\n')
    pep = tmp_path/(name+'.txt');pep.write_text('\n'.join(peptides)+'\n');argv = []
    for i, text in enumerate(annotations):
        path = tmp_path/f'{name}{i}.gff';path.write_text(text);argv += ['-g', str(path)]
    out = tmp_path/name
    assert cli_main(['-a', str(genome), '-p', str(pep), '-o', str(out), '-t', '1', *argv, *extra]) == 0
    return out


def test_c_terminal_peptide_is_supported_under_both_stop_conventions(tmp_path):
    for name in ('gtf_stop_inside', 'gtf22_stop_outside', 'stop_outside_without_row', 'ncbi_gff3'):
        out = run(tmp_path, [FORMATS[name]], ['SAEDGTWVFNQ'], name=name)
        record, = table(out/'diagnostics/annotation/gene_model_evidence.tsv')
        assert record['category'] == 'peptide_supported' and record['complete_stop'] == 'True'
        assert table(out/'diagnostics/refinement/annotation_change_proposals.tsv') == []


def test_two_stop_conventions_are_one_consensus_model(tmp_path):
    out = run(tmp_path, [FORMATS['gtf22_stop_outside'], FORMATS['ncbi_gff3']], ['SAEDGTWVFNQ'])
    rows = table(out/'diagnostics/consensus/decisions.tsv')
    assert len(rows) == 1 and rows[0]['complete'] == 'True' and rows[0]['status'] == 'primary'
    assert len(rows[0]['sources'].replace(',', ';').split(';')) == 2
    assert (out/'consensus_proteins.faa').read_text().splitlines()[1] == PROTEIN


def test_internal_stop_and_slippage_never_reach_the_consensus(tmp_path):
    codons = [CDS[i:i+3] for i in range(0, len(CDS), 3)];codons[5] = 'TAA';cds = ''.join(codons)
    sequence = 'C'*60+cds+'C'*90+CDS+'C'*60;b = 60+len(cds)+90
    bad = row('CDS', 60, 60+len(cds), 'Parent=bad', 0);good = row('CDS', b, b+len(CDS), 'Parent=good', 0)
    slip = row('CDS', b, b+31, 'ID=s;Parent=slip', 0)+row('CDS', b+30, b+len(CDS), 'ID=s;Parent=slip', 0)
    out = run(tmp_path, [bad+good+slip, bad+good], ['SAEDGTWVFNQ'], sequence)
    proteins = (out/'consensus_proteins.faa').read_text()
    assert proteins.count('>') == 1 and '*' not in proteins and PROTEIN in proteins
    excluded = table(out/'diagnostics/consensus/excluded_source_models.tsv')
    assert sorted((r['original_transcript_id'], r['status']) for r in excluded) == [
        ('bad', 'excluded_internal_stop'), ('bad', 'excluded_internal_stop'), ('slip', 'excluded_overlapping_CDS_ribosomal_slippage')]
    summary = json.loads((out/'diagnostics/reports/summary.json').read_text())['consensus']
    assert summary['source_models_excluded'] == 3 and summary['proteins_with_internal_stop'] == 0
    assert any(r['reason'] == 'internal_stop' for r in table(out/'diagnostics/reports/annotation_input_report.tsv'))


def test_peptide_across_a_frameshift_is_explained_and_drawable(tmp_path):
    first = dna('MAPEPTIDEACDEFGHILR');second = first[-1]+dna('SAEDGTWVFNQK*')[1:]
    genome = 'C'*30+first+second[1:]+'C'*60;k = 30+len(first)
    slip = row('CDS', 30, k, 'ID=c;Parent=slip', 0)+row('CDS', k-1, k-1+len(second), 'ID=c;Parent=slip', 0)
    peptide = str(load(tmp_path, slip, genome)[0].protein)
    out = run(tmp_path, [slip], [peptide[12:30]], genome, extra=['--non-tryptic'])
    model, = table(out/'diagnostics/annotation/gene_model_evidence.tsv')
    assert model['distinct_peptides'] == '1' and model['category'] == 'ambiguous'
    bed = (out/'peptides.bed').read_text().split('\t')
    sizes = [int(x) for x in bed[10].split(',')];starts = [int(x) for x in bed[11].split(',')]
    assert all(starts[i]+sizes[i] <= starts[i+1] for i in range(len(starts)-1))
    assert table(out/'diagnostics/refinement/annotation_change_proposals.tsv') == []


def test_consensus_gff3_lists_every_gene_before_its_transcripts(tmp_path):
    g = lambda kind, a, b, at: f'c\tG\t{kind}\t{a}\t{b}\t.\t+\t.\t{at}\n'
    source = tmp_path/'in.gff3'
    source.write_text('##gff-version 3\n'+g('mRNA', 50, 90, 'ID=t2;Parent=g1')+g('exon', 50, 90, 'ID=t2.e1;Parent=t2')+
                      g('gene', 100, 200, 'ID=g1')+g('mRNA', 100, 200, 'ID=t1;Parent=g1')+g('CDS', 100, 200, 'ID=t1.c1;Parent=t1')+
                      g('gene', 10, 20, 'ID=g0')+g('mRNA', 10, 20, 'ID=t0;Parent=g0'))
    ordered_gff3(source, tmp_path/'out.gff3')
    rows = [line.split('\t') for line in (tmp_path/'out.gff3').read_text().splitlines()[1:]]
    assert [(r[2], r[3]) for r in rows] == [('gene', '10'), ('mRNA', '10'), ('gene', '50'), ('mRNA', '50'), ('exon', '50'), ('mRNA', '100'), ('CDS', '100')]
    assert rows[2][4] == '200'


def test_recoded_consensus_protein_is_written_with_u(tmp_path):
    (tmp_path/'p.faa').write_text('>GS.ga.t1\nMA*K\n>GS.gb.t1\nMC*K\n')
    assert consensus_proteins(tmp_path/'p.faa', tmp_path/'o.faa', {'GS.ga.t1': 'MAUK'}) == 1
    assert (tmp_path/'o.faa').read_text() == '>GS.ga.t1\nMAUK\n>GS.gb.t1\nMC*K\n'


# --- RNA reconstruction ------------------------------------------------------------

def test_transdecoder_reads_sense_strand_and_both_orientations_of_unstranded(tmp_path, monkeypatch):
    from gapms_v1 import rnaseq
    (tmp_path/'g.fa').write_text('>chr1\n'+SEQUENCE+'\n');pysam.faidx(str(tmp_path/'g.fa'))
    commands = []

    class Stop(Exception):pass

    def fake(command, cwd, log, record, env=None):
        commands.append([str(c) for c in command])
        if 'stringtie' in str(command[0]):
            Path(command[command.index('-o')+1]).write_text(''.join(
                row('transcript', A, END, f'gene_id "{n}"; transcript_id "{n}";', strand=s)+row('exon', A, END, f'gene_id "{n}"; transcript_id "{n}";', strand=s)
                for n, s in (('plus', '+'), ('unknown', '.'))))
        else:raise Stop
    monkeypatch.setattr(rnaseq, 'find_tool', lambda name: name)
    monkeypatch.setattr(rnaseq, 'run_command', fake)
    args = SimpleNamespace(output=tmp_path, bam=Path('r.bam'), threads=1, resume=False, rna_library='unstranded', genetic_code=1, min_orf_aa=100)
    with pysam.FastaFile(str(tmp_path/'g.fa')) as ref, pytest.raises(Stop):
        rnaseq.reconstruct(args, ref, {'chr1': len(SEQUENCE)}, [])
    assert '-S' in commands[-1] and commands[-1][0] == 'TransDecoder.LongOrfs'
    orientation = {r['transcript_id']: r['input_strand'] for r in table(tmp_path/'transcripts/transcript_orientation.tsv')}
    text = (tmp_path/'transcripts/assembled_transcripts.fa').read_text().split('>')[1:]
    fasta = {t.split('\n')[0]: t.split('\n')[1] for t in text}
    plus = next(k for k, s in orientation.items() if s == '+');unknown = next(k for k, s in orientation.items() if s == '.')
    assert set(fasta) == {plus, unknown, unknown+'.reverse'}
    assert fasta[unknown+'.reverse'] == reverse(fasta[unknown])


def test_reverse_orientation_projects_to_the_minus_strand(tmp_path):
    sequence = 'C'*50+reverse(CDS)+'C'*37;n = len(sequence)
    transcripts = tmp_path/'t.gtf';transcripts.write_text(row('exon', 0, n, 'gene_id "g"; transcript_id "u";', strand='.'))
    start = reverse(sequence).index(CDS)
    (tmp_path/'td.gff3').write_text(
        f'u.reverse\tT\tmRNA\t1\t{n}\t.\t+\t.\tID=u.reverse.p1;Parent=GENE.u~~u.reverse.p1\n'
        f'u.reverse\tT\tCDS\t{start+1}\t{start+len(CDS)}\t.\t+\t0\tID=cds.u.reverse.p1;Parent=u.reverse.p1\n')
    convert_transdecoder_to_genome_gtf(tmp_path/'td.gff3', transcripts, tmp_path/'o.gtf')
    model, = load(tmp_path, (tmp_path/'o.gtf').read_text(), sequence, name='o2.gtf', infer=False)
    assert model.strand == '-' and model.protein == PROTEIN and model.complete_start and model.complete_stop


def test_resume_refuses_another_transdecoder_release(tmp_path, monkeypatch):
    from gapms_v1 import workflow
    (tmp_path/'g.fa').write_text('>chr1\n'+SEQUENCE+'\n');(tmp_path/'p.txt').write_text('SAEDGTWVFNQ\n')
    bam = tmp_path/'r.bam'
    with pysam.AlignmentFile(bam, 'wb', header={'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr1', 'LN': len(SEQUENCE)}]}):pass
    version = ['7.0.0'];reached = []
    monkeypatch.setattr(workflow, 'tool_versions', lambda bam: {'TransDecoder.Predict': {'path': '/x', 'version_output': version[0]}})

    def interrupted(*args):reached.append(1);raise RuntimeError('interrupted')
    monkeypatch.setattr(workflow, 'reconstruct', interrupted)
    argv = ['-a', str(tmp_path/'g.fa'), '-p', str(tmp_path/'p.txt'), '-b', str(bam), '-o', str(tmp_path/'o'), '-t', '1']
    assert cli_main(argv) == 1 and len(reached) == 1
    assert cli_main(argv+['--resume']) == 1 and len(reached) == 2
    version[0] = '5.5.0'
    assert cli_main(argv+['--resume']) == 1 and len(reached) == 2
