"""Read GTF, GFF2 and GFF3 gene models from different producers as one record type.

Rows are interpreted by their own attribute syntax, not by the file extension
(Helixer and ANNEVO, for example, write GFF3 attributes into ``.gtf`` files):

* ``key=value`` rows are GFF3: the Parent relationship decides the transcript.
  ``transcript_id`` on a GFF3 row is only a label (NCBI writes it on exons but
  not on CDS), so it is used only when no Parent exists.
* ``key value`` rows are GTF/GFF2: ``transcript_id`` decides, with fallbacks for
  producers that use other keys (JGI ``name``) or bare transcript labels.

A transcript that cannot be used is skipped and reported; it never prevents the
rest of the annotation from being read.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass, field
import gzip
import io
import re
from urllib.parse import unquote

_ATTRIBUTE = re.compile(
    r'(?:^|;)\s*([^\s=;]+)\s*(?:=\s*|\s+)'
    r'("(?:[^"\\]|\\.)*"|\'(?:[^\'\\]|\\.)*\'|[^;]*)')
_GFF3 = re.compile(r'\s*[^\s;="]+\s*=')
_BARE = re.compile(r'[\w.:%+|/-]+')

CDS = {'cds', 'coding_exon', 'cds_exon'}
EXON = {'exon', 'noncoding_exon', 'pseudogenic_exon'}
UTR = {'utr', 'five_prime_utr', 'three_prime_utr', '5utr', '3utr', "5'-utr", "3'-utr", "5'utr", "3'utr",
       'utr5', 'utr3', 'utr_5', 'utr_3', 'five_prime_untranslated_region', 'three_prime_untranslated_region',
       'five_prime_utr_exon', 'three_prime_utr_exon'}
STOP = {'stop_codon'}
RECODED = {'selenocysteine', 'stop_codon_redefined_as_selenocysteine', 'stop_codon_redefined_as_pyrrolysine'}
PROTEIN = {'protein', 'polypeptide', 'mature_protein_region'}
GENE = {'gene', 'pseudogene', 'ncrna_gene', 'transposable_element_gene', 'protein_coding_gene'}
# Not part of a gene model; their attributes are not parsed.
IGNORED = {'match', 'match_part', 'cdna_match', 'est_match', 'protein_match', 'region', 'biological_region',
           'enhancer', 'silencer', 'intron', 'start_codon', 'sequence_feature', 'chromosome', 'scaffold', 'contig',
           'supercontig', 'repeat_region', 'dispersed_repeat', 'simple_repeat', 'transcription_start_site', 'tss', 'tts'}
GTF_KEYS = ('transcript_id', 'transcriptid', 'parent', 'protein_id', 'proteinid', 'name', 'transcript', 'mrna', 'sequence')
SLIPPAGE = 2  # nucleotides shared by neighbouring CDS segments of one translation
TRANSL_EXCEPT = re.compile(r'pos:(?:complement\()?(?:join\()?(\d+)(?:\.\.(\d+))?.*?aa:(\w+)')


def attribute_values(text):
    """Lower-case keys with undecoded values; the last duplicate key wins."""
    result = {}
    for match in _ATTRIBUTE.finditer(text):
        key, value = match.groups()
        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in '"\'':
            value = re.sub(r'\\([\\"\'])', r'\1', value[1:-1])
        result[key.lower()] = value
    return result


def attributes(text):
    return {key: unquote(value) for key, value in attribute_values(text).items()}


def is_gff3(text):
    return bool(_GFF3.match(text))


def present(value):
    return value if value and value != '.' else None


def open_text(path):
    """Plain or gzip/BGZF text, recognised by content rather than by extension."""
    with open(path, 'rb') as stream:
        compressed = stream.read(2) == b'\x1f\x8b'
    raw = gzip.open(path, 'rb') if compressed else open(path, 'rb')
    return io.TextIOWrapper(raw, encoding='utf-8-sig', errors='replace')


def annotation_rows(path):
    """(line number, nine columns) of every feature row."""
    with open_text(path) as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith('##FASTA') or line.startswith('>'):
                break
            line = line.rstrip('\r\n')
            if not line.strip() or line.startswith(('#', 'track ', 'browser ')):
                continue
            parts = line.split('\t')
            if len(parts) > 9 and not any(p.strip() for p in parts[9:]):
                parts = parts[:9]
            if len(parts) != 9:
                raise ValueError(f'{path}:{number}: expected 9 tab-separated annotation columns, found {len(parts)}')
            yield number, parts


def gtf_key_order(path, sample=20000):
    """Prefer the identity key that exon and CDS rows have in common.

    Producers disagree about the key: JGI exons carry ``transcriptId`` while the
    CDS of the same transcript carry ``proteinId``, and only ``name`` joins them.
    """
    seen = Counter()
    keys = defaultdict(Counter)
    for _, parts in annotation_rows(path):
        feature = parts[2].lower()
        kind = 'CDS' if feature in CDS else 'exon' if feature in EXON else None
        if kind is None or is_gff3(parts[8]):
            continue
        seen[kind] += 1
        values = attribute_values(parts[8])
        keys[kind].update(key for key in GTF_KEYS if present(values.get(key)))
        if sum(seen.values()) >= sample:
            break
    shared = [key for key in GTF_KEYS if seen and all(keys[kind][key] >= .95*n for kind, n in seen.items())]
    return tuple(shared[:1]) + tuple(key for key in GTF_KEYS if key not in shared[:1])


def identities(text, kind, nodes, key_order):
    """Transcript identifiers of one exon/CDS/stop row."""
    values = attribute_values(text)
    if is_gff3(text):
        if present(values.get('parent')):
            # Split before URL decoding: an encoded comma belongs to an identifier.
            parents = [unquote(p.strip()) for p in values['parent'].split(',') if p.strip()]
            return resolve_parents(parents, nodes), values
        chain = ('derives_from', 'transcript_id', 'protein_id') + (('id',) if kind == 'CDS' else ()) + ('gene_id',)
        for key in chain:
            if present(values.get(key)):
                return [unquote(values[key])], values
        return [], values
    for key in key_order:
        value = present(values.get(key))
        if value:
            return [unquote(p.strip()) for p in (value.split(',') if key == 'parent' else [value]) if p.strip()], values
    bare = text.strip().rstrip(';').strip()
    if _BARE.fullmatch(bare) and bare != '.':
        return [unquote(bare)], values
    return ([unquote(values['gene_id'])] if present(values.get('gene_id')) else []), values


def resolve_parents(parents, nodes):
    """Transcripts among the Parents: drop a protein or gene listed besides its transcript."""
    resolved = []
    for parent in parents:
        node = nodes.get(parent)
        if node and node.kind in PROTEIN:
            origin = node.derives or node.parent
            if origin and (origin in parents or origin in nodes):
                parent = origin
        resolved.append(parent)
    resolved = list(dict.fromkeys(resolved))
    if len(resolved) > 1:
        transcripts = [p for p in resolved if not (p in nodes and nodes[p].kind in GENE)]
        resolved = transcripts or resolved
    return resolved


@dataclass
class Node:
    kind: str
    parent: str = None
    derives: str = None
    genes: dict = field(default_factory=dict)      # (contig, strand) -> gene; identifiers can be reused
    spans: set = field(default_factory=set)


@dataclass
class Record:
    """One transcript as annotated; coordinates are zero-based, half-open."""
    id: str
    gene: str
    chrom: str
    strand: str
    exons: list = field(default_factory=list)
    cds: list = field(default_factory=list)        # (left, right, phase, protein_id, ID)
    stops: list = field(default_factory=list)
    utrs: list = field(default_factory=list)
    recoded: set = field(default_factory=set)      # annotated recoded stop codons (first genomic base)
    scoped: bool = False


def read_nodes(path):
    nodes = {}
    for _, parts in annotation_rows(path):
        feature = parts[2].lower()
        if feature in CDS or feature in EXON or feature in UTR or feature in STOP or feature in RECODED or feature in IGNORED:
            continue
        text = parts[8]
        values = attribute_values(text)
        gff3 = is_gff3(text)
        if gff3:
            identifier = present(values.get('id'))
        elif feature in GENE:
            # A gene and its transcript may carry the same name in GTF/GFF2.
            continue
        else:
            identifier = present(values.get('transcript_id')) or present(values.get('id'))
            if not identifier and _BARE.fullmatch(text.strip().rstrip(';').strip() or ' '):
                identifier = text.strip().rstrip(';').strip()
        if not identifier:
            continue
        identifier = unquote(identifier)
        parent = present(values.get('parent'))
        node = nodes.setdefault(identifier, Node(feature))
        node.parent = node.parent or (unquote(parent.split(',')[0].strip()) if parent else None)
        node.derives = node.derives or (unquote(values['derives_from']) if present(values.get('derives_from')) else None)
        gene = present(values.get('gene_id')) or (parent.split(',')[0].strip() if parent else None)
        if gene:
            node.genes.setdefault((parts[0], parts[6]), unquote(gene))
        try:
            node.spans.add((parts[0], parts[6], int(parts[3])-1, int(parts[4])))
        except ValueError:
            pass
    return nodes


def separate_spans(node, chrom, strand):
    """Disjoint copies of one transcript identifier on the same contig and strand."""
    if node is None or node.kind in GENE:
        return []
    spans = sorted((a, b) for c, s, a, b in node.spans if c == chrom and s == strand)
    if len(spans) < 2 or any(x[1] > y[0] for x, y in zip(spans, spans[1:])):
        return []
    return spans


def read_records(path, lengths, allow_unstranded=False):
    """Return (records, skipped): usable transcripts and [(transcript, reason, detail)]."""
    nodes = read_nodes(path)
    key_order = gtf_key_order(path)
    records = {}
    skipped = {}
    unidentified = []
    for number, parts in annotation_rows(path):
        chrom, _, feature, left, right, _, strand, phase, text = parts
        feature = feature.lower()
        kind = 'CDS' if feature in CDS else 'exon' if feature in EXON else 'UTR' if feature in UTR else \
            'stop' if feature in STOP else 'recoded' if feature in RECODED else None
        if kind is None:
            continue
        try:
            left, right = int(left)-1, int(right)
        except ValueError:
            raise ValueError(f'{path}:{number}: feature coordinates are not integers') from None
        if left >= right:
            raise ValueError(f'{path}:{number}: feature end precedes its start')
        parents, values = identities(text, kind, nodes, key_order)
        if not parents:
            if kind in {'CDS', 'exon'}:
                unidentified.append(number)
            continue
        reason = None
        if chrom not in lengths:
            reason = 'contig_not_in_assembly'
        elif left < 0 or right > lengths[chrom]:
            reason = 'feature_outside_contig'
        elif strand not in {'+', '-'} and not (allow_unstranded and strand == '.' and kind == 'exon'):
            reason = 'no_strand'
        for tid in parents:
            node = nodes.get(tid)
            if reason:
                skipped.setdefault((chrom, strand, tid), (reason, f'line {number}: {chrom}:{left+1}-{right}({strand})'))
                continue
            key = tid
            for a, b in separate_spans(node, chrom, strand):
                if a <= left and right <= b:
                    key = f'{tid}@{a+1}'
            gene = present(values.get('gene_id'))
            gene = unquote(gene) if gene else node.genes.get((chrom, strand), tid) if node and node.kind not in GENE else tid
            record = records.setdefault((chrom, strand, key), Record(key, gene, chrom, strand))
            if record.gene == tid != gene:
                record.gene = gene
            if kind == 'exon':
                record.exons.append((left, right))
            elif kind == 'UTR':
                record.utrs.append((left, right))
            elif kind == 'stop':
                record.stops.append((left, right))
            elif kind == 'recoded':
                record.recoded.add((left, right))
            else:
                record.cds.append((left, right, phase if phase in {'0', '1', '2'} else '.',
                                   values.get('protein_id', ''), values.get('id', '')))
                if 'transl_except' in values:
                    for hit in TRANSL_EXCEPT.finditer(unquote(values['transl_except'])):
                        if hit.group(3).lower() != 'term':
                            record.recoded.add((int(hit.group(1))-1, int(hit.group(2) or hit.group(1))))
    if unidentified and not records and not skipped:
        raise ValueError(f'{path}:{unidentified[0]}: exon/CDS rows have no transcript identity (transcript_id, Parent, protein_id or a bare label)')
    # A transcript with an unusable part is not usable as a whole.
    broken = {(chrom, tid) for chrom, strand, tid in skipped}
    result = []
    for (chrom, strand, key), record in records.items():
        base = key.rsplit('@', 1)[0] if key not in nodes else key
        if (chrom, key) in broken or (chrom, base) in broken:
            skipped.setdefault((chrom, strand, key), ('part_of_transcript_unusable', ''))
            continue
        if record.exons or record.cds or (record.utrs and record.cds):
            result.append(record)
    counts = Counter(reason for reason, _ in skipped.values())
    if not result:
        if counts:
            reason, detail = next(iter(skipped.values()))
            advice = {'contig_not_in_assembly': 'the annotation and the assembly use different sequence names',
                      'feature_outside_contig': 'the annotation was probably made for another assembly',
                      'no_strand': 'exon/CDS strand must be + or -'}.get(reason, reason)
            raise ValueError(f'{path}: no usable transcript; {advice} ({detail})')
        raise ValueError(f'{path}: no exon/CDS transcript models')
    outside = counts['feature_outside_contig']
    if outside > 10 and outside > .01*(len(result)+outside):
        detail = next(d for r, d in skipped.values() if r == 'feature_outside_contig')
        raise ValueError(f'{path}: {outside} transcripts lie outside their contigs ({detail}); the annotation was probably made for another assembly')
    report = [(tid, reason, detail) for (chrom, strand, tid), (reason, detail) in skipped.items()]
    if unidentified:
        report.append(('', 'rows_without_transcript_identity', f'{len(unidentified)} rows, first at line {unidentified[0]}'))
    result = [part for record in result for part in separate_proteins(record, nodes)]
    scopes = defaultdict(set)
    for record in result:
        scopes[record.id].add((record.chrom, record.strand))
    for record in result:
        record.scoped = len(scopes[record.id]) > 1
    return result, report


def overlap(intervals):
    intervals = sorted(intervals)
    return max((a[1]-b[0] for a, b in zip(intervals, intervals[1:])), default=0)


def separate_proteins(record, nodes):
    """One record per translation when a transcript (or a gene used as Parent) has several."""
    if not record.cds:
        return [record]
    groups = defaultdict(list)
    proteins = {row[3] for row in record.cds}
    if len(proteins) > 1 and '' not in proteins:
        for row in record.cds:
            groups[row[3]].append(row)
    elif overlap({row[:2] for row in record.cds}) > SLIPPAGE:
        for row in record.cds:
            groups[row[4]].append(row)
        if '' in groups or len(groups) < 2 or any(overlap({r[:2] for r in rows}) > SLIPPAGE for rows in groups.values()):
            return [record]
    if len(groups) < 2:
        return [record]
    result = []
    for name, rows in groups.items():
        inside = all(any(a <= r[0] and r[1] <= b for a, b in record.exons) for r in rows)
        result.append(Record(f'{record.id}|{unquote(name)}', record.gene, record.chrom, record.strand,
                             exons=list(record.exons) if inside else [], cds=rows,
                             stops=list(record.stops),
                             recoded=set(record.recoded)))
    return result
