'''
hyperspace
ben demaree 2022
computing intersection of spacers with select genomic elements
'''

import pybedtools
import subprocess
import pandas as pd
import os

def make_beds(spacers,
              pam,
              gene_info,
              window_center,
              window_radius):
    '''make pybedtools intervals for spacers (including pam) and spacer cut windows'''

    # create pybedtools objects for spacers to intersect with lists of features
    # create two types of bed:
    # spacer_bed: includes PAM + spacer coordinates
    # spacer_bed_windows: predicted cut window extending from 3' end of spacer
    # for window bed, make a window of radius [window_radius] that is centered [window_center] bp to the 5' side of the spacer's 3' end
    # note: for bed files, start is inclusive and end is non-inclusive
    spacer_bed = []
    spacer_bed_windows = []

    # get pam length
    pam_len = len(pam)

    for s in spacers:

        if s.strand == '+':
            spacer_win_center = s.end + window_center
            spacer_win_start, spacer_win_end = str(spacer_win_center - window_radius), str(
                spacer_win_center + window_radius)
            spacer_bed_windows += [gene_info.gene_chrom + '\t' + spacer_win_start + '\t' + spacer_win_end + '\t' + s.id]
            spacer_bed += [gene_info.gene_chrom + '\t' + str(s.start - 1 - pam_len) + '\t' + str(s.end) + '\t'
                           + s.id]

        else:
            spacer_win_center = s.start - 1 - window_center
            spacer_win_start, spacer_win_end = str(spacer_win_center - window_radius), str(
                spacer_win_center + window_radius)
            spacer_bed_windows += [gene_info.gene_chrom + '\t' + spacer_win_start + '\t' + spacer_win_end + '\t' + s.id]
            spacer_bed += [gene_info.gene_chrom + '\t' + str(s.start - 1) + '\t' + str(s.end + pam_len) + '\t'
                           + s.id]

    spacer_bed = pybedtools.BedTool('\n'.join(spacer_bed), from_string=True)
    spacer_bed_windows = pybedtools.BedTool('\n'.join(spacer_bed_windows), from_string=True)

    return spacer_bed, spacer_bed_windows


def make_gene_feature_beds(gene_info):
    '''generate a pybedtools bed objects for gene features (intron/exon/etc...)'''

    # create gene feature bed files from strings

    # exons
    exon_bed = '\n'.join([gene_info.gene_chrom + '\t'
                             + str(gene_info.exon_starts[i]) + '\t'
                             + str(gene_info.exon_ends[i]) + '\t'
                             + str(gene_info.exon_names[i])
                             for i in range(len(gene_info.exon_starts))])
    exon_bed = pybedtools.BedTool(exon_bed, from_string=True).sort()

    # introns
    intron_bed = '\n'.join([gene_info.gene_chrom + '\t'
                             + str(gene_info.intron_starts[i]) + '\t'
                             + str(gene_info.intron_ends[i]) + '\t'
                             + str(gene_info.intron_names[i])
                             for i in range(len(gene_info.intron_starts))])
    intron_bed = pybedtools.BedTool(intron_bed, from_string=True).sort()

    # CDS - for the CDS, we need to intersect with the exons
    cds_bed_unspliced = pybedtools.BedTool(gene_info.gene_chrom + '\t'
                                           + str(gene_info.cds_left) + '\t'
                                           + str(gene_info.cds_right) + '\tCDS', from_string=True).sort()
    cds_bed = cds_bed_unspliced.intersect(exon_bed)

    # UTRs - for the UTRs, we need to intersect with the exons
    # 5' UTR
    utr_5_bed_unspliced = pybedtools.BedTool(gene_info.gene_chrom + '\t'
                                             + str(gene_info.utr_5[0]) + '\t'
                                             + str(gene_info.utr_5[1]) + '\t5_UTR', from_string=True).sort()
    utr_5_bed = utr_5_bed_unspliced.intersect(exon_bed)

    # 3' UTR
    utr_3_bed_unspliced = pybedtools.BedTool(gene_info.gene_chrom + '\t'
                                             + str(gene_info.utr_3[0]) + '\t'
                                             + str(gene_info.utr_3[1]) + '\t3_UTR', from_string=True).sort()
    utr_3_bed = utr_3_bed_unspliced.intersect(exon_bed)

    return exon_bed, intron_bed, cds_bed, utr_5_bed, utr_3_bed


def get_intersections_gene(spacers,
                           gene_info,  # newly added
                           spacer_bed_windows,
                           exon_bed,
                           intron_bed,
                           cds_bed,
                           utr_5_bed,
                           utr_3_bed,
                           window_size):
    '''compute intersection of spacer cut windows with gene features'''

    # get hits to gene features (based on window)
    # exons
    for row in spacer_bed_windows.intersect(exon_bed, wo=True):
        spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
        feature_name = str(row).strip().split('\t')[7]
        overlap_bp = int(str(row).strip().split('\t')[8])
        spacers[spacer_id_num].gene_features.append(feature_name)
        spacers[spacer_id_num].in_gene = True
        spacers[spacer_id_num].in_exon = True
        spacers[spacer_id_num].exon_fraction = round(overlap_bp / window_size, 2)

    # introns
    for row in spacer_bed_windows.intersect(intron_bed, wo=True):
        spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
        feature_name = str(row).strip().split('\t')[7]
        overlap_bp = int(str(row).strip().split('\t')[8])
        spacers[spacer_id_num].gene_features.append(feature_name)
        spacers[spacer_id_num].in_gene = True
        spacers[spacer_id_num].in_intron = True
        spacers[spacer_id_num].intron_fraction = round(overlap_bp / window_size, 2)

    # CDS
    for row in spacer_bed_windows.intersect(cds_bed, wo=True):
        spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
        feature_name = str(row).strip().split('\t')[7]
        overlap_bp = int(str(row).strip().split('\t')[8])
        spacers[spacer_id_num].gene_features.append(feature_name)
        spacers[spacer_id_num].in_gene = True
        spacers[spacer_id_num].in_cds = True
        spacers[spacer_id_num].cds_fraction = round(overlap_bp / window_size, 2)

    # 5' UTR
    for row in spacer_bed_windows.intersect(utr_5_bed, wo=True):
        spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
        feature_name = str(row).strip().split('\t')[7]
        overlap_bp = int(str(row).strip().split('\t')[8])
        spacers[spacer_id_num].gene_features.append(feature_name)
        spacers[spacer_id_num].in_gene = True
        spacers[spacer_id_num].in_5_utr = True
        spacers[spacer_id_num].utr_5_fraction = round(overlap_bp / window_size, 2)

    # 3' UTR
    for row in spacer_bed_windows.intersect(utr_3_bed, wo=True):
        spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
        feature_name = str(row).strip().split('\t')[7]
        overlap_bp = int(str(row).strip().split('\t')[8])
        spacers[spacer_id_num].gene_features.append(feature_name)
        spacers[spacer_id_num].in_gene = True
        spacers[spacer_id_num].in_3_utr = True
        spacers[spacer_id_num].utr_3_fraction = round(overlap_bp / window_size, 2)

    # junction sites
    junction_ranges = []
    for i in range(len(exon_bed)):
        start = int(str(exon_bed[i]).split('\t')[1])
        junction_ranges += [i for i in range(start-2, start)]
        end = int(str(exon_bed[i]).split('\t')[2])
        junction_ranges += [i for i in range(end, end+2)]

    for spacer in spacers:
        if spacer.strand == '+':
            cut_site = spacer.start + 17
        else:
            cut_site = spacer.end - 17
        splice_dist = min([abs(x - cut_site) for x in junction_ranges])
        if splice_dist <= window_size*3:
            spacer.splice_junction_dist = splice_dist
        else:
            spacer.splice_junction_dist = None

    return spacers


def get_intersections_ccres(spacers,
                            spacer_bed_windows,
                            encode_ccre_bed):
    '''compute intersection of spacer cut windows with ccres'''
    if encode_ccre_bed == None:
        return spacers, None

    # read in ccre bed file
    ccre_bed = pybedtools.BedTool(encode_ccre_bed)

    # get ccre hits (based on window)
    for row in spacer_bed_windows.intersect(ccre_bed, wb=True):
        spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
        encode_label = str(row).strip().split('\t')[9]
        encode_acc = str(row).strip().split('\t')[8]
        spacers[spacer_id_num].in_ccre = True
        if encode_acc not in spacers[spacer_id_num].encode_accessions:
            spacers[spacer_id_num].encode_accessions.append(encode_acc)
            spacers[spacer_id_num].encode_labels.append(encode_label)

    return spacers, ccre_bed


def get_intersections_cpg(spacers,
                          cpg_filepath):
    '''compute intersection of spacer cut windows with cpg islands'''

    # Read the CpG island
    cols = ["index", "chrom", "start", "end", "name", "length", "gcContent", "obsExp", "score"]
    df = pd.read_csv(cpg_filepath, sep="\t", names=cols, usecols=[0, 1, 2, 3, 4, 5, 6, 7, 8])

    # Check if the spacer overlaps any CpG island
    df = df[df['chrom'].str.contains(spacers[0].chrom)]
    df['mid'] = (df['start'] + df['end']) / 2
    for spacer in spacers:
        # Check for overlap
        overlap = (df['start'] <= spacer.end) & (df['end'] >= spacer.start)
        if any(overlap):
            spacer.cpg_island = True
        else:
            spacer.cpg_island = False
        spacer.distance_to_cpg = int(min(abs(df['mid'] - (spacer.start + spacer.end) / 2)))

    return spacers


def get_intersections_genehancer(spacers,
                                 gene_info,
                                 spacer_bed_windows,
                                 genehancer_bed,
                                 transcript_searching,
                                 genehancer_interactions_de_bed,
                                 genehancer_locus_bed):
    '''compute intersection of spacer cut windows with genehancer double elite elements'''

    if genehancer_bed == None and genehancer_interactions_de_bed == None:
        return spacers, None

    else:
        # save dict of genehancer labels for each feature
        genehancer_df = pd.read_csv(genehancer_bed,
                                    delimiter='\t',
                                    names=['chrom',
                                        'chromStart',
                                        'chromEnd',
                                        'name',
                                        'score',
                                        'strand',
                                        'thickStart',
                                        'thickEnd',
                                        'reserved',
                                        'evidenceSources',
                                        'elementType',
                                        'eliteness'])
        genehancer_label_dict = dict(zip(genehancer_df['name'],
                                        genehancer_df['elementType']))

        # from the db of double elite interactions, save genehancer ids for associations with the target gene
        genehancer_interaction_df = pd.read_csv(genehancer_interactions_de_bed,
                                                delimiter='\t',
                                                names=['chrom',
                                                    'chromStart',
                                                    'chromEnd',
                                                    'name',
                                                    'score',
                                                    'value',
                                                    'geneAssociationMethods',
                                                    'color',
                                                    'geneHancerChrom',
                                                    'geneHancerStart',
                                                    'geneHancerEnd',
                                                    'geneHancerIdentifier',
                                                    'geneHancerStrand',
                                                    'geneChrom',
                                                    'geneStart',
                                                    'geneEnd',
                                                    'geneName',
                                                    'geneStrand'])
        genehancer_ids_target = genehancer_interaction_df[genehancer_interaction_df['geneName'] == gene_info.gene_name]['geneHancerIdentifier']
        genehancer_interaction_dict = dict(zip(genehancer_ids_target,
                                            [gene_info.gene_name] * len(genehancer_ids_target)))

        # read in genehancer db and intersect with spacer windows
        genehancer_bed = pybedtools.BedTool(genehancer_bed)

        open(genehancer_locus_bed, 'a').close()

        for row in spacer_bed_windows.intersect(genehancer_bed, wb=True):
            spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
            genehancer_id = str(row).strip().split('\t')[7]
            if transcript_searching:
                # spacer searching for specific gene
                # only report those hits which are associated with the given gene in the double elite dataset
                if genehancer_id in genehancer_interaction_dict:
                    spacers[spacer_id_num].in_genehancer_de = True
                    spacers[spacer_id_num].genehancer_de_ids.append(genehancer_id)
                    spacers[spacer_id_num].genehancer_de_labels.append(genehancer_label_dict[genehancer_id])
                # create a bed file containing only the genehancer elements to be plotted in this locus
                with open(genehancer_locus_bed, 'w') as f:
                    for row in genehancer_bed:
                        if str(row).strip().split('\t')[3] in genehancer_interaction_dict:
                            f.write(str(row))
            else:
                # spacer searching for intergenic region
                # since there is no input gene, report all the hits
                spacers[spacer_id_num].in_genehancer_de = True
                spacers[spacer_id_num].genehancer_de_ids.append(genehancer_id)
                spacers[spacer_id_num].genehancer_de_labels.append(genehancer_label_dict[genehancer_id])
                # create a bed file containing only the genehancer elements to be plotted in this locus
                with open(genehancer_locus_bed, 'w') as f:
                    for row in genehancer_bed:
                        f.write(str(row))

    genehancer_locus_bed = pybedtools.BedTool(genehancer_locus_bed)

    return spacers, genehancer_locus_bed


def get_intersections_dbsnp(spacers,
                            pam,
                            gene_info,
                            spacer_bed,
                            dbsnp_bb,
                            temp_dir):
    '''compute intersection of spacer windows with common sites of variation in dbsnp'''

    if dbsnp_bb == None:
        return spacers, None
    
    else:

        # create and read in bed file for dbsnp in the search region
        # this is the dbsnp common database, where each minor allele freq. is >1%
        dbsnp_out = temp_dir + 'dbsnp_region.bed'
        # print(dbsnp_bb, dbsnp_out)

        # extract relevant window as bed file from dbsnp bigbed
        #cmd = ['bigBedToBed %s -chrom=%s -start=%s -end=%s %s' % (dbsnp_bb,gene_info.gene_chrom,gene_info.left_pos,gene_info.right_pos,dbsnp_out)]
        #pipe = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        #out, err = pipe.communicate()
        #result = out.decode()
        #print("Result : ",result)
        #print("err : ",err)
        subprocess.call('programs/bigBedToBed %s -chrom=%s -start=%s -end=%s %s' % (dbsnp_bb,
                                                                        gene_info.gene_chrom,
                                                                        gene_info.left_pos,
                                                                        gene_info.right_pos,
                                                                        dbsnp_out),
                        shell=True)

        # read dbsnp intersection bed file
        dbsnp_bed = pybedtools.BedTool(dbsnp_out)

        # get pam length
        pam_len = len(pam)

        # get dbsnp hits (based on spacer footprint)
        # flag if snp only hits N base of pam
        for row in spacer_bed.intersect(dbsnp_bed, wb=True):
            intersect_bases = range(int(str(row).strip().split('\t')[1]), int(str(row).strip().split('\t')[2]))
            spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
            if spacers[spacer_id_num].strand == '+':
                spacer_pam_bases = range(spacers[spacer_id_num].start - 1 - pam_len, spacers[spacer_id_num].start - 1)
                spacer_pam_n_bases = [spacer_pam_bases[i] for i in range(pam_len) if pam[i] == 'N']

            else:
                spacer_pam_bases = range(spacers[spacer_id_num].end, spacers[spacer_id_num].end + pam_len)
                spacer_pam_n_bases = [spacer_pam_bases[i] for i in range(pam_len) if pam[::-1][i] == 'N']

            dbsnp_n_base_pam_hit = True
            for b in intersect_bases:
                if b not in spacer_pam_n_bases:
                    dbsnp_n_base_pam_hit = False
                    break

            # extract the allele info from 1000 genomes data
            rsid = str(row).strip().split('\t')[7]
            t_genomes_maf = str(row).strip().split('\t')[13].split(',')[0]
            ref_is_minor = ('refIsMinor' in str(row).strip().split('\t')[18])

            # if 1000 genomes data is not available for this snp (this should not happen)
            if t_genomes_maf == '-inf':
                pass
            else:
                # extract minor allele frequency
                maf = round(float(t_genomes_maf), 4)
                spacers[spacer_id_num].dbsnp_n_base_pam_hit.append(dbsnp_n_base_pam_hit)
                spacers[spacer_id_num].dbsnp_rsids.append(rsid)
                spacers[spacer_id_num].dbsnp_mafs.append(maf)
                spacers[spacer_id_num].dbsnp_ref_is_minor.append(ref_is_minor)

    return spacers, dbsnp_bed


def get_closest_genes(spacers,
                      gene_info,
                      spacer_bed_windows,
                      transcript_df):
    '''compute overlaps with neighboring genes in the transcript table'''

    # create a bed file of genes (excl. target) using txstart/end coordinates
    transcript_bed = []
    for idx, r in transcript_df.iterrows():
        if gene_info.gene_name != r['GeneName']:
            gene_transcript = r['GeneName'] + '/' + r['Transcript_ID']
            transcript_bed += [r['chrom'] + '\t' + str(r['txStart']) + '\t' + str(r['txEnd']) + '\t' + gene_transcript]
    transcript_bed = pybedtools.BedTool('\n'.join(transcript_bed), from_string=True)

    # get nearest gene and distance to gene for each spacer
    for row in spacer_bed_windows.sort().closest(transcript_bed.sort(), d=True):
        spacer_id_num = int(str(row).strip().split('\t')[3].split('.')[-1])
        nearby_gene = str(row).strip().split('\t')[7]
        gene_distance = int(str(row).strip().split('\t')[8])

        # save nearby gene info to spacer object
        spacers[spacer_id_num].nearest_genes.append(nearby_gene)
        spacers[spacer_id_num].distance_to_nearest_genes = gene_distance

        # if spacer window overlaps gene, mark as a collision
        if gene_distance == 0:
            spacers[spacer_id_num].gene_collision = True

    return spacers
