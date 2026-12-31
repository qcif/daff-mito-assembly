#!/usr/bin/env python3
"""In-silico PCR for primer-defined barcodes (spec §2 stage 13).

Finds where a primer pair would bind on the assembled contigs and returns
the sequence between the two sites, primers excluded, in the forward
primer's 5'->3' orientation. Searches both strands, and across the origin
of circular contigs.

Coordinates are 1-based inclusive on the + strand. A feature that crosses
the origin of a circular contig has ``end`` greater than the contig length,
as in GFF3.
"""

COMPLEMENT = str.maketrans('ACGTRYMKSWBDHVN', 'TGCAYRKMSWVHDBN')
# The template bases each primer base pairs with.
IUPAC = {
    'A': 'A', 'C': 'C', 'G': 'G', 'T': 'T', 'R': 'AG', 'Y': 'CT',
    'M': 'AC', 'K': 'GT', 'S': 'CG', 'W': 'AT', 'B': 'CGT', 'D': 'AGT',
    'H': 'ACT', 'V': 'ACG', 'N': 'ACGT',
}

REASON_SITE_NOT_FOUND = 'primer_site_not_found'
REASON_NOT_PAIRED = 'primers_not_paired'
REASON_LENGTH = 'product_length_out_of_range'
REASON_MULTIPLE = 'multiple_products'


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def find_sites(template: str, n_starts: int, primer: str, limit: int):
    """``(sites, best)``: every ``(start, mismatches)`` with at most
    ``limit`` mismatches among the first ``n_starts`` 0-based positions,
    and the fewest mismatches seen anywhere (None if there is no
    position to test). An ambiguous template base is a mismatch."""
    sites = []
    best = None
    size = len(primer)
    allowed = [IUPAC[base] for base in primer]
    for start in range(min(n_starts, len(template) - size + 1)):
        # Stop counting once a site can neither qualify nor be the best.
        ceiling = size if best is None else max(limit, best)
        mismatches = 0
        for offset in range(size):
            if template[start + offset] not in allowed[offset]:
                mismatches += 1
                if mismatches > ceiling:
                    break
        else:
            if best is None or mismatches < best:
                best = mismatches
            if mismatches <= limit:
                sites.append((start, mismatches))
    return sites, best


def _span(start: int, length: int, contig_len: int) -> tuple:
    """1-based inclusive span, starting within the contig."""
    first = start % contig_len + 1
    return first, first + length - 1


def _contig_products(seqid, seq, circular, forward, reverse, limit) -> tuple:
    """Every facing primer pair on one contig, with the number of sites
    and the fewest mismatches seen for each primer."""
    length = len(seq)
    template = seq + seq if circular else seq
    counts = {'forward': 0, 'reverse': 0}
    best = {'forward': [], 'reverse': []}
    products = []
    pairings = (
        ('+', ('forward', forward), ('reverse', revcomp(reverse))),
        ('-', ('reverse', reverse), ('forward', revcomp(forward))),
    )
    for strand, (left_name, left), (right_name, right) in pairings:
        found = {}
        for name, primer in ((left_name, left), (right_name, right)):
            found[name], fewest = find_sites(template, length, primer, limit)
            counts[name] += len(found[name])
            if fewest is not None:
                best[name].append(fewest)
        for left_start, left_mm in found[left_name]:
            inner = left_start + len(left)
            for right_start, right_mm in found[right_name]:
                gap = right_start - inner
                if circular:
                    gap %= length
                span = len(left) + gap + len(right)
                if gap < 1 or span > length:
                    continue
                start, end = _span(inner, gap, length)
                sequence = template[start - 1:end]
                sites = {
                    left_name: (*_span(left_start, len(left), length),
                                left_mm),
                    right_name: (*_span(right_start, len(right), length),
                                 right_mm),
                }
                products.append({
                    'seqid': seqid, 'strand': strand,
                    'start': start, 'end': end, 'length': gap,
                    'sequence': (
                        sequence if strand == '+' else revcomp(sequence)),
                    'forward': sites['forward'],
                    'reverse': sites['reverse'],
                })
    return products, counts, best


def _worst_mismatches(product: dict) -> int:
    return max(product['forward'][2], product['reverse'][2])


def amplify(
    contigs: dict, circular_ids: set, forward: str, reverse: str,
    max_mismatches: int, length_range: list,
) -> dict:
    """Search every contig and decide the outcome.

    The closest match wins: among products inside ``length_range``, only
    those whose worse primer has the fewest mismatches are kept, and
    ``n_weaker`` counts the rest. A looser site is therefore used only when
    no closer one exists.

    Returns ``products``, ``n_weaker``, ``reason`` (None when recovered)
    and ``best_mismatches``, the fewest seen for each primer. Several
    products with one identical sequence are copies of the same locus, as
    in a plastid inverted repeat, and all are returned as recovered.
    Equally close products that differ are returned with
    ``multiple_products``. When every product is outside ``length_range``,
    only the shortest is returned."""
    products = []
    counts = {'forward': 0, 'reverse': 0}
    best = {'forward': [], 'reverse': []}
    for seqid, seq in contigs.items():
        found, n_sites, fewest = _contig_products(
            seqid, seq.upper(), seqid in circular_ids, forward, reverse,
            max_mismatches)
        products.extend(found)
        for name in counts:
            counts[name] += n_sites[name]
            best[name].extend(fewest[name])

    shortest, longest = length_range
    in_range = [p for p in products if shortest <= p['length'] <= longest]
    closest = min(map(_worst_mismatches, in_range), default=None)
    kept = [p for p in in_range if _worst_mismatches(p) == closest]
    n_weaker = len(in_range) - len(kept)
    reason = None
    if not all(counts.values()):
        reason = REASON_SITE_NOT_FOUND
    elif not products:
        reason = REASON_NOT_PAIRED
    elif not kept:
        reason = REASON_LENGTH
        kept = [min(products, key=lambda p: p['length'])]
    elif len({p['sequence'] for p in kept}) > 1:
        reason = REASON_MULTIPLE
    return {
        'products': kept,
        'n_weaker': n_weaker,
        'reason': reason,
        'best_mismatches': {
            name: min(values, default=None) for name, values in best.items()},
    }


def _closeness(result: dict) -> tuple:
    """Sort key: mismatches in the worse primer, then in both."""
    return min(
        (_worst_mismatches(p), p['forward'][2] + p['reverse'][2])
        for p in result['products'])


def amplify_with_fallbacks(
    contigs: dict, circular_ids: set, primer_sets: list,
) -> tuple:
    """``(primer_set, result)`` for the pair whose outcome is used.

    The first pair decides whenever it gives a product of the right
    length. Otherwise the closest-matching fallback is used, or the first
    pair's outcome if no fallback gives a product either."""
    candidates = []
    for primers in primer_sets:
        result = amplify(
            contigs, circular_ids, primers['forward']['seq'],
            primers['reverse']['seq'], primers['max_mismatches'],
            primers['product_length'])
        usable = result['reason'] in (None, REASON_MULTIPLE)
        if primers is primer_sets[0]:
            first = primers, result
            if usable:
                return first
        elif usable:
            candidates.append((primers, result))
    return min(
        candidates, key=lambda pair: _closeness(pair[1]), default=first)
