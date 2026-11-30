"""Source-aware coding paths in zero-based, half-open genomic coordinates."""
from collections import Counter
from dataclasses import dataclass, field
import json
from pathlib import Path

from peplocus.sequence import join_blocks, translate, project
from .annotation_io import SLIPPAGE, attributes, overlap, read_records  # noqa: F401 (attributes is re-exported)
from .common import LOG, stable_id


@dataclass
class Model:
    id: str
    source: str
    original_id: str
    gene: str
    chrom: str
    strand: str
    exons: list = field(default_factory=list)
    cds: list = field(default_factory=list)
    phases: dict = field(default_factory=dict)
    protein: str = ''
    coding: list = field(default_factory=list)
    issues: list = field(default_factory=list)
    complete_start: bool = False
    complete_stop: bool = False
    notes: list = field(default_factory=list)

    @property
    def intervals(self):
        return self.exons or self.cds

    @property
    def junctions(self):
        return tuple((a[1], b[0]) for a, b in zip(self.cds, self.cds[1:]) if a[1] < b[0])

    def project(self, start, end):
        return project(start, end, self.coding, self.strand)

    def signature(self):
        return (self.chrom, self.strand, tuple(self.coding))


def merge_intervals(intervals):
    """Union of intervals; touching intervals are joined."""
    merged = []
    for left, right in sorted(set(intervals)):
        if merged and left <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], right))
        else:
            merged.append((left, right))
    return merged


def trimmed_path(cds, strand, trim):
    """CDS segments in translation order without the first ``trim`` nucleotides."""
    result = []
    for left, right in (cds if strand == '+' else reversed(cds)):
        removed = min(trim, right-left)
        trim -= removed
        if strand == '+':left += removed
        else:right -= removed
        if left < right:result.append((left, right))
    return result


def segment_phases(cds, strand, trim):
    phases = {};used = -trim
    for interval in (cds if strand == '+' else list(reversed(cds))):
        phases[interval] = str((-used) % 3)
        used += interval[1]-interval[0]
    return phases


def codon_after(model, length):
    """Genomic blocks of the codon after the CDS, read along the annotated transcript.

    Without annotated sequence downstream of the CDS the genome is read through.
    Returns None when the transcript ends inside that codon or the contig ends.
    """
    end = model.cds[-1][1] if model.strand == '+' else model.cds[0][0]
    downstream = []
    for left, right in (model.exons if model.strand == '+' else reversed(model.exons)):
        if model.strand == '+' and right > end:downstream.append((max(left, end), right))
        elif model.strand == '-' and left < end:downstream.append((left, min(right, end)))
    if not downstream:
        block = (end, end+3) if model.strand == '+' else (end-3, end)
        return [block] if 0 <= block[0] and block[1] <= length else None
    result = [];need = 3
    for left, right in downstream:
        take = min(need, right-left)
        result.append((left, left+take) if model.strand == '+' else (right-take, right))
        need -= take
        if not need:break
    return sorted(result) if not need else None


def contains_stop(model, reference, blocks, genetic_code):
    return translate(join_blocks(reference, model.chrom, model.strand, blocks), genetic_code) == '*'


def append_stop(model, blocks):
    """Add the stop codon to CDS (and to exons, when these end with the CDS)."""
    first = model.cds[0 if model.strand == '+' else -1]
    trim = int(model.phases[first]) if model.phases[first] != '.' else 0
    known = trim if model.phases[first] != '.' else '.'
    merged = list(model.cds)
    for block in (sorted(blocks) if model.strand == '+' else sorted(blocks, reverse=True)):
        # Join only with the segment it touches; other segments keep their boundaries.
        edge = -1 if model.strand == '+' else 0
        left, right = merged[edge]
        if model.strand == '+' and block[0] == right:merged[edge] = (left, block[1])
        elif model.strand == '-' and block[1] == left:merged[edge] = (block[0], right)
        elif model.strand == '+':merged.append(block)
        else:merged.insert(0, block)
    model.cds = merged
    if model.exons and any(not any(a <= x and y <= b for a, b in model.exons) for x, y in blocks):
        model.exons = merge_intervals(model.exons+list(blocks))
    model.phases = segment_phases(model.cds, model.strand, trim)
    if known == '.':
        model.phases[model.cds[0 if model.strand == '+' else -1]] = '.'


def include_stop_codon(model, stops, reference, length, genetic_code, infer):
    """Give every model one convention: the stop codon is part of the CDS.

    GTF places it outside the CDS (GTF2.2, Ensembl, GENCODE, GeneMark), GFF3 inside.
    An annotated stop codon is added when it directly follows the CDS along the
    transcript, also when an intron interrupts it. Without stop_codon rows the CDS
    grows only if the next codon of the transcript is an in-frame stop.
    """
    first = model.cds[0 if model.strand == '+' else -1]
    trim = int(model.phases[first]) if model.phases[first] != '.' else 0
    path = trimmed_path(model.cds, model.strand, trim)
    size = sum(b-a for a, b in path)
    if not size or size % 3:
        return None
    aa = translate(join_blocks(reference, model.chrom, model.strand, path), genetic_code)
    if aa.endswith('*'):
        return 'included'
    following = codon_after(model, length)
    outside = []
    for a, b in merge_intervals(stops):
        if not any(x <= a and b <= y for x, y in model.cds):outside.append((a, b))
    end = model.cds[-1][1] if model.strand == '+' else model.cds[0][0]
    downstream = all(a >= end if model.strand == '+' else b <= end for a, b in outside)
    if outside and downstream and sum(b-a for a, b in outside) == 3:
        consecutive = merge_intervals(following or []) == outside
        # CDS-only files do not show where the intron before a stop exon lies.
        without_exons = merge_intervals(model.exons) in ([], merge_intervals(model.cds)) or \
            merge_intervals(model.exons) == merge_intervals(list(model.cds)+outside)
        if (consecutive or without_exons) and contains_stop(model, reference, outside, genetic_code):
            append_stop(model, outside)
            return 'annotated_stop_added'
    if infer and following and contains_stop(model, reference, following, genetic_code):
        append_stop(model, following)
        return 'in_frame_stop_added'
    return None


def choose_frame(model, declared, reference, genetic_code):
    """First-codon offset of the CDS; the declared phase wins unless it cannot be used."""
    def protein(trim):
        path = trimmed_path(model.cds, model.strand, trim)
        dna = join_blocks(reference, model.chrom, model.strand, path)
        return dna, translate(dna, genetic_code)

    def clean(trim):
        dna, aa = protein(trim)
        return bool(aa) and '*' not in aa[:-1]

    if declared != '.':
        trim = int(declared)
        if trim and not clean(trim):
            dna, aa = protein(0)
            if clean(0) and dna[:3].upper() == 'ATG' and len(dna) % 3 == 0 and aa.endswith('*'):
                model.notes.append('declared_first_phase_replaced_by_complete_ORF')
                return 0, '0'
        return trim, declared
    if clean(0):
        # An unphased file is not a doubtful model when frame 0 translates cleanly.
        if len(protein(0)[0]) % 3 == 0:
            model.notes.append('first_CDS_phase_unknown_frame_zero_is_open')
            return 0, '0'
        model.issues.append('first_CDS_phase_unknown_assumed_zero')
        return 0, '.'
    candidates = [trim for trim in (1, 2) if clean(trim)]
    if len(candidates) == 1:
        model.issues.append('first_CDS_phase_unknown_inferred_from_open_frame')
        return candidates[0], str(candidates[0])
    model.issues.append('first_CDS_phase_unknown_assumed_zero')
    return 0, '.'


def finish_coding(model, reference, genetic_code, recoded=()):
    """Derive path, protein, completeness and issues from the final CDS."""
    first = model.cds[0 if model.strand == '+' else -1]
    trim = int(model.phases[first]) if model.phases[first] != '.' else 0
    model.coding = trimmed_path(model.cds, model.strand, trim)
    dna = join_blocks(reference, model.chrom, model.strand, model.coding)
    aa = translate(dna, genetic_code)
    model.complete_start = dna[:3].upper() == 'ATG'
    model.complete_stop = len(dna) % 3 == 0 and aa.endswith('*')
    protein = aa[:-1] if aa.endswith('*') else aa
    if recoded and '*' in protein:
        residues = list(protein)
        for i, residue in enumerate(residues):
            if residue != '*':continue
            blocks = model.project(3*i, 3*i+3)
            if any(x < b and a < y for a, b in blocks for x, y in recoded):
                residues[i] = 'U' if dna[3*i:3*i+3].upper() == 'TGA' else 'X'
                model.notes.append('annotated_recoded_stop_codon')
        protein = ''.join(residues)
    model.protein = protein
    if '*' in protein:model.issues.append('internal_stop')
    if len(dna) % 3:model.issues.append('partial_terminal_codon')


def load_models(path, source, reference, lengths, genetic_code=1, allow_unstranded=False, infer_stops=False, report=None):
    """Read GTF/GFF2/GFF3 transcripts; one transcript never prevents loading the others.

    ``infer_stops`` adds an in-frame stop that directly follows a CDS annotated
    without it; used for supplied annotations, not for reconstructed ORFs.
    ``report`` receives dictionaries describing skipped and adjusted transcripts.
    """
    records, skipped = read_records(path, lengths, allow_unstranded)
    report = report if report is not None else []
    for tid, reason, detail in skipped:
        report.append(dict(source=source, transcript_id=tid, status='skipped', reason=reason, detail=detail))
    models = [];counts = Counter()
    for record in records:
        identity = (record.chrom, record.strand, record.id) if record.scoped else record.id
        model = Model(stable_id('M', source, identity), source, record.id, record.gene, record.chrom, record.strand)
        models.append(model)
        for left, right, phase, _, _ in record.cds:
            interval = (left, right)
            if interval in model.phases and model.phases[interval] != phase:
                model.issues.append('conflicting_duplicate_CDS_phase')
            model.phases[interval] = phase
        model.cds = sorted(model.phases)
        exons = record.exons or (record.utrs+model.cds if record.utrs and model.cds else [])
        # Overlapping or touching exon rows, and CDS outside the exon rows, describe one exon set.
        model.exons = sorted(set(exons))
        if any(a[1] > b[0] for a, b in zip(model.exons, model.exons[1:])) or not record.exons:
            model.exons = merge_intervals(exons)
        if model.exons and any(not any(a <= x and y <= b for a, b in model.exons) for x, y in model.cds):
            model.exons = merge_intervals(model.exons+model.cds)
        if not model.cds:
            model.issues.append('no_CDS_annotation')
            continue
        shared = overlap(model.cds)
        if shared > 0:
            reason = 'overlapping_CDS_ribosomal_slippage' if shared <= SLIPPAGE else 'overlapping_CDS_segments'
            model.issues.append(reason)
            report.append(dict(source=source, transcript_id=record.id, status='kept_as_annotation_only', reason=reason,
                               detail=f'{model.chrom}:{model.cds[0][0]+1}-{model.cds[-1][1]}({model.strand}); explains peptides, excluded from consensus'))
        coding = model.cds if model.strand == '+' else model.cds[::-1]
        trim, phase = choose_frame(model, model.phases[coding[0]], reference, genetic_code)
        expected = segment_phases(model.cds, model.strand, trim)
        inconsistent = any(model.phases[i] != '.' and model.phases[i] != expected[i] for i in coding[1:])
        model.phases[coding[0]] = phase
        if shared <= 0:
            outcome = include_stop_codon(model, record.stops, reference, lengths[model.chrom], genetic_code, infer_stops)
            if outcome:
                counts[outcome] += 1
                if outcome != 'included':model.notes.append(outcome)
        finish_coding(model, reference, genetic_code, record.recoded)
        if inconsistent:
            if 'internal_stop' in model.issues or 'partial_terminal_codon' in model.issues:
                model.issues.append('inconsistent_internal_CDS_phase')
            else:
                # One uninterrupted open frame: the phase column, not the model, is wrong.
                model.notes.append('inconsistent_internal_CDS_phase_recomputed')
                first = model.phases[model.cds[0 if model.strand == '+' else -1]]
                model.phases = segment_phases(model.cds, model.strand, trim)
                model.phases[model.cds[0 if model.strand == '+' else -1]] = first
        counts.update('note_'+note for note in set(model.notes) if not note.endswith('stop_added'))
        counts.update('issue_'+issue for issue in set(model.issues))
        if 'internal_stop' in model.issues:
            report.append(dict(source=source, transcript_id=record.id, status='excluded_from_consensus', reason='internal_stop',
                               detail=f'{model.chrom}:{model.cds[0][0]+1}-{model.cds[-1][1]}({model.strand})'))
    coding_models = sum(bool(m.cds) for m in models)
    summary = dict(transcripts=len(models), coding=coding_models, skipped=len(skipped), **{k: counts[k] for k in sorted(counts)})
    report.append(dict(source=source, transcript_id='', status='summary', reason='', detail=json.dumps(summary, sort_keys=True)))
    if skipped:
        reasons = Counter(reason for _, reason, _ in skipped)
        LOG.warning('%s: skipped %s of %s transcripts (%s)', source, len(skipped), len(skipped)+len(models),
                    ', '.join(f'{reason} {n}' for reason, n in sorted(reasons.items())))
    if counts['annotated_stop_added'] or counts['in_frame_stop_added']:
        LOG.info('%s: stop codon outside the CDS was added for %s of %s coding transcripts (%s from stop_codon rows, %s from the in-frame genome codon)',
                 source, counts['annotated_stop_added']+counts['in_frame_stop_added'], coding_models,
                 counts['annotated_stop_added'], counts['in_frame_stop_added'])
    return sorted(models, key=lambda m: m.id)


CANONICAL_INTRONS = {'GT-AG', 'GC-AG', 'AT-AC'}


def intron_motifs(model, reference):
    """Donor-acceptor dinucleotides of each CDS intron, read on the model strand."""
    complement = str.maketrans('ACGTN', 'TGCAN')
    motifs = []
    for (a, b), (c, d) in zip(model.cds, model.cds[1:]):
        if b >= c:
            continue
        donor, acceptor = reference.fetch(model.chrom, b, b+2).upper(), reference.fetch(model.chrom, c-2, c).upper()
        if model.strand == '-':
            donor, acceptor = acceptor.translate(complement)[::-1], donor.translate(complement)[::-1]
        motifs.append(donor+'-'+acceptor)
    return motifs


def flag_noncanonical_introns(models, reference):
    """Mark predicted models whose introns are not canonical on their own strand."""
    for model in models:
        if any(m not in CANONICAL_INTRONS for m in intron_motifs(model, reference)):
            model.issues.append('noncanonical_intron')


def write_models(models, path):
    """Write CDS paths with explicit source and stable model IDs; no input edits."""
    with Path(path).open('w') as stream:
        for model in sorted(models, key=lambda m: (m.chrom, min(m.intervals), m.strand, m.id)):
            intervals = model.intervals
            left = min(a for a,b in intervals); right = max(b for a,b in intervals)
            # JSON string escaping is compatible with quoted GTF attributes.
            attrs = '; '.join(k+' '+json.dumps(str(v)) for k,v in [
                ('gene_id', model.source+':'+model.gene), ('transcript_id', model.id),
                ('original_transcript_id',model.original_id),('annotation_source',model.source)])+';'
            stream.write(f'{model.chrom}\tGAPMS_v1\ttranscript\t{left+1}\t{right}\t.\t{model.strand}\t.\t{attrs}\n')
            for a,b in model.exons:
                stream.write(f'{model.chrom}\tGAPMS_v1\texon\t{a+1}\t{b}\t.\t{model.strand}\t.\t{attrs}\n')
            for a,b in model.cds:
                phase = model.phases.get((a,b), '.')
                stream.write(f'{model.chrom}\tGAPMS_v1\tCDS\t{a+1}\t{b}\t.\t{model.strand}\t{phase}\t{attrs}\n')


def write_proteins(models, path):
    with Path(path).open('w') as stream:
        for model in sorted(models, key=lambda m:m.id):
            if model.protein:
                stream.write(f'>{model.id}\n{model.protein}\n')
