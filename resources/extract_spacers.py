'''
hyperspace
ben demaree 2022
extracting spacers from a selected genomic locus
'''

import numpy as np
import regex as re
from collections import Counter
import operator
import RNA

# define a class for storing spacer data
class Spacer(object):
    # class for storing spacer metadata

    def __init__(self,
                 seq,
                 pam,
                 nt5,
                 gc,
                 chrom,
                 start,
                 end,
                 strand,
                 tss_dist,
                 repeats_bp):
        self.seq = seq  # spacer sequence (5' > 3' orientation) - always all uppercase
        self.pam = pam  # pam sequence (5' > 3' orientation) - always all uppercase
        self.nt5 = nt5 # fifth nucleotide upstream from the spacer sequence start
        self.gc = gc  # gc percentage of spacer
        self.chrom = chrom  # chromosome where spacer is located
        self.start = start  # start position on template (left side) - inclusive
        self.end = end  # end position on template (right side) - inclusive
        self.strand = strand  # strand (+/-)
        self.tss_dist = tss_dist  # distance from tss to 3' end of spacer (negative = upstream, positive = downstream)
        self.repeats_bp = repeats_bp  # number of repeat (masked as lowercase) bases in spacer

        # make coordinate string
        self.coords = str(chrom) + ':' + str(start) + '-' + str(end)

        # make link to ucsc genome browser with spacer highlighted (excl. PAM)
        # left_url = 'https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position='
        # right_url = '&hgt.out2=submit1&highlight=hg38.'
        # self.ucsc_link = left_url + self.coords + right_url + self.coords

        # set all feature intersection flags to 'False' by default
        # gene features
        self.gene_features = []
        self.in_gene = False

        # exonic overlap
        self.in_exon = False
        self.exon_fraction = 0

        # intronic overlap
        self.in_intron = False
        self.intron_fraction = 0

        # cds overlap
        self.in_cds = False
        self.cds_fraction = 0

        # 5' utr overlap
        self.in_5_utr = False
        self.utr_5_fraction = 0

        # 3' utr overlap
        self.in_3_utr = False
        self.utr_3_fraction = 0

        # splice disruption
        #self.splice_disruptor = False

        # reg element overlap
        self.in_ccre = False
        self.in_genehancer_de = False
        self.encode_accessions = []
        self.encode_labels = []
        self.genehancer_de_ids = []
        self.genehancer_de_labels = []

        # snp overlap
        self.dbsnp_rsids = []
        self.dbsnp_mafs = []
        self.dbsnp_ref_is_minor = []
        self.dbsnp_n_base_pam_hit = []

        # nearby genes
        self.nearest_genes = []
        self.distance_to_nearest_genes = []
        self.gene_collision = False


def rc(seq):
    '''reverse complement a DNA sequence. sequence can be lower or uppercase'''

    complement = {'A': 'T',
                  'C': 'G',
                  'G': 'C',
                  'T': 'A',
                  'N': 'N',
                  'a': 't',
                  'c': 'g',
                  'g': 'c',
                  't': 'a',
                  'n': 'n'}

    return ''.join(complement[base] for base in reversed(seq))


def get_spacers(gene_info,
                genome,
                pam,
                spacer_length,
                sort_order,
                tss_window,
                start_coord,
                end_coord,
                additional_lengths,
                promoter_only):
    '''search for all spacer sequences in the query sequence. save all hits to Spacer objects in a list'''

    # list of all Spacer objects found
    spacers = []

    # start coordinate is always the left-most base of the spacer
    pam = pam.upper()
    pam_len = len(pam)
    pam_regex = pam.replace('N', '[ATCG]')
    pam_rc_regex = rc(pam).replace('N', '[ATCG]')

    pam_matches = re.finditer(pam_regex, gene_info.gene_seq.upper(), overlapped=True)
    pam_rc_matches = re.finditer(pam_rc_regex, gene_info.gene_seq.upper(), overlapped=True)

    # alt lengths
    if len(additional_lengths) > 0:
        alt_lengths = additional_lengths
        alt_names = [f"{l}-mer" for l in alt_lengths]
    else:
        alt_lengths = None

    # look for matches to '+' strand
    for m in pam_matches:
        spacer_start = m.start() + pam_len
        spacer_end = spacer_start + spacer_length
        pam_seq = gene_info.gene_seq[m.start():(m.start() + pam_len)]
        nt5 = gene_info.gene_seq[m.start()-1]
        spacer_seq = gene_info.gene_seq[spacer_start:spacer_end]
        if alt_lengths is not None:
            alt_seqs = [gene_info.gene_seq[spacer_start:spacer_start + l] for l in alt_lengths]

        if len(spacer_seq) != spacer_length:
            continue
        spacer_repeats_bp = sum(1 for b in spacer_seq if b.islower())
        spacer_gc = round(sum(1 for x in spacer_seq.upper() if x in 'GC') / len(spacer_seq) * 100, 1)
        if gene_info.gene_strand == '+':
            tss_dist = (gene_info.left_pos + spacer_end) - gene_info.gene_tx_start
        else:
            tss_dist = gene_info.gene_tx_start - (gene_info.left_pos + spacer_end)

        if 'N' in spacer_seq.upper():
            pass
        else:
            # save spacer object
            spacer = Spacer(spacer_seq.upper(),
                                  pam_seq.upper(),
                                  nt5.upper(),
                                  spacer_gc,
                                  gene_info.gene_chrom,
                                  gene_info.left_pos + spacer_start + 1,
                                  gene_info.left_pos + spacer_end,
                                  '+',
                                  tss_dist,
                                  spacer_repeats_bp)
            if alt_lengths is not None:
                for name, seq in zip(alt_names, alt_seqs):
                    setattr(spacer, name, seq.upper())
            spacers.append(spacer)


    # look for matches to '-' strand
    for m in pam_rc_matches:
        spacer_end = m.start()
        spacer_start = spacer_end - spacer_length
        pam_seq = rc(gene_info.gene_seq[m.start():(m.start() + pam_len)])
        nt5 = rc(gene_info.gene_seq[spacer_end + pam_len])
        spacer_seq = rc(gene_info.gene_seq[spacer_start:spacer_end])
        if alt_lengths is not None:
            alt_seqs = [rc(gene_info.gene_seq[spacer_end - l:spacer_end]) for l in alt_lengths]

        if len(spacer_seq) != spacer_length:
            continue
        spacer_repeats_bp = sum(1 for b in spacer_seq if b.islower())
        spacer_gc = round(sum(1 for x in spacer_seq.upper() if x in 'GC') / len(spacer_seq) * 100, 1)
        if gene_info.gene_strand == '+':
            tss_dist = (gene_info.left_pos + spacer_end) - gene_info.gene_tx_start
        else:
            tss_dist = gene_info.gene_tx_start - (gene_info.left_pos + spacer_end)

        if 'N' in spacer_seq.upper():
            pass

        else:
            # save spacer object
            spacer = Spacer(spacer_seq.upper(),
                                  pam_seq.upper(),
                                  nt5.upper(),
                                  spacer_gc,
                                  gene_info.gene_chrom,
                                  gene_info.left_pos + spacer_start + 1,
                                  gene_info.left_pos + spacer_end,
                                  '-',
                                  tss_dist,
                                  spacer_repeats_bp)
            if alt_lengths is not None:
                for name, seq in zip(alt_names, alt_seqs):
                    setattr(spacer, name, seq.upper())
            spacers.append(spacer)


    # filter spacers according to distance from TSS, if selected
    if promoter_only:
        spacers = [s for s in spacers if s.tss_dist <= tss_window]

    # filter spacers according to start/end coordinate, if selected
    if start_coord != -1:
        spacers = [s for s in spacers if s.end >= start_coord]
    if end_coord != -1:
        spacers = [s for s in spacers if s.start <= end_coord]

    # if no spacers found, quit the program
    assert len(spacers) > 0, 'No valid spacers found!'

    # count spacers that appear more than once in this list (duplicates)
    # a spacer is counted as a duplicate if the sequence matches (regardless of pam)
    spacer_seq_counts = Counter([s.seq for s in spacers])
    dup_count = 0
    for s in spacers:
        if spacer_seq_counts[s.seq] > 1:
            s.duplicate_in_region = True
            dup_count += 1
        else:
            s.duplicate_in_region = False

    # print spacer count metrics
    if tss_window >= 0:
        print('\n%d total spacers (%s PAM) were found in the selected %d bp interval (+/- %s bp from TSS).' % (len(spacers),
                                                                                                               pam,
                                                                                                               2 * tss_window,
                                                                                                               tss_window))
    elif (start_coord != -1) or (end_coord != -1):
        print('\n%d total spacers (%s PAM) were found in the selected region.' % (len(spacers),
                                                                                  pam))

    else:
        print('\n%d total spacers (%s PAM) were found in the %d bp target region.' % (len(spacers),
                                                                                      pam,
                                                                                      len(gene_info.gene_seq)))

    print('Of these, %s spacers have sequences that appear more than once in the target region.\n' % dup_count)


    # sort spacers by start coordinate or by distance from tss
    if sort_order == 'start_pos':
        spacers = sorted(spacers, key=operator.attrgetter('start'))
    elif sort_order == 'tss_dist':
        spacers = sorted(spacers, key=operator.attrgetter('tss_dist'))

    # assign spacer ids by sort order
    for i in range(len(spacers)):
        spacers[i].id = f"{gene_info.gene_name}.{genome}.{str(i).zfill(5)}"

    return spacers

def check_complementarity(
        spacers,
        scaffold_sequence,
        tail_bp,
        max_gc_prct
):
    """
    Checks self-complementarity of a DNA sequence that will be used as an RNA oligo.

    Parameters:
        seq (str): DNA sequence (e.g., 20-mer)
        min_overlap (int): Minimum number of base pairs to consider

    Returns:
        list of spacer objects with complementarity info added
    """

    rna_scaffold = scaffold_sequence.replace('T', 'U')
    for spacer in spacers:
        seq = rna_scaffold + spacer.seq.upper().replace('T', 'U')
        tail_len = len(spacer.seq.upper())
        full_len = len(seq)
        problematic = False

        # Use viennarna to calculate RNA folding
        (dot_bracket_str, mfe) = RNA.fold(seq)

        # Check positions of closing ')' in the last 3 nt
        tail_bracket = dot_bracket_str[-tail_len:]
        tail_idx = [full_len - i - 1 for i in range(tail_bp)]
        paired_positions = [dot_bracket_str[i] == ')' for i in tail_idx]

        if all(paired_positions):
            reduced_bracket = ''.join([dot_bracket_str[i] for i in range(len(seq) - tail_bp - 4)]) # 4nt stem loop
            end_seq = seq[-tail_bp:]
            gc_fraction = (end_seq.count('C') + end_seq.count('G'))/tail_bp

            if reduced_bracket.count('(') >= tail_bp and gc_fraction >= max_gc_prct:
                problematic = True

        # Add results to spacer object
        spacer.dot_bracket = tail_bracket
        spacer.rna_comp_mfe = np.round(mfe, 3)
        spacer.rna_comp_3p_annealing = problematic

    return spacers

def check_poly_n_stretches(spacers):
    """Count the number of poly A, G, C, T stretches."""

    for spacer in spacers:
        for base in "AGCT":
            # Find all stretches like 'AAAA', 'GG', etc.
            matches = re.findall(f"{base}+", spacer.seq)
            # Find the longest stretch (length), or 0 if none found
            max_stretch = max((len(m) for m in matches), default=0)
            setattr(spacer, f"max_poly-{base}", max_stretch)

    return spacers