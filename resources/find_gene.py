'''
hyperspace
ben demaree 2022
functions for looking up transcript IDs of genes
'''
import pysam
import pandas as pd
import numpy as np
import subprocess
import os

# define a class for storing information about the target gene
class GeneInfo(object):

    def __init__(self,
                 gene_name,
                 transcript_id,
                 isoforms,
                 table_entry,
                 table_path,
                 transcript_searching):  # spacer searching for transcript (True) or intergenic regions (False)
        self.gene_name = gene_name
        self.transcript_id = transcript_id
        self.isoforms = isoforms
        self.table_entry = table_entry
        self.table_path = table_path
        self.transcript_searching = transcript_searching

    def validate(self,
                 upstream_bases,
                 downstream_bases,
                 avoid_collisions):
        '''define and validate gene search region parameters'''

        # define search area coordinates (including bases up and downstream of TxStart/End)
        # TxStart is always less than TxEnd, so for '-' strand genes the TSS is actually at TxEnd

        self.gene_chrom = str(self.table_entry['chrom'])
        self.gene_strand = self.table_entry['strand']
        assert self.gene_strand == '-' or self.gene_strand == '+'

        if self.transcript_searching == 1:

            # set exon/intron starts and ends
            self.exon_starts = [int(n) for n in self.table_entry['exonStarts'].split(',') if n != '']
            self.exon_ends = [int(n) for n in self.table_entry['exonEnds'].split(',') if n != '']

            self.intron_starts = self.exon_ends[:-1]
            self.intron_ends = self.exon_starts[1:]

            # set un-stranded cds coordinates
            self.cds_left = self.table_entry['cdsStart']
            self.cds_right = self.table_entry['cdsEnd']

            # check that the gene starts and ends with exons
            assert (self.exon_starts[0] == self.table_entry['txStart']) and (self.exon_ends[-1] == self.table_entry['txEnd'])

            # gene is on + strand
            if self.gene_strand == '+':
                self.exon_names = ['Exon%d' % i for i in range(1, len(self.exon_starts) + 1)]
                self.intron_names = ['Intron%d' % i for i in range(1, len(self.intron_starts) + 1)]

                self.gene_tx_start = self.table_entry['txStart']
                self.gene_tx_end = self.table_entry['txEnd']

                self.cds_start = self.cds_left
                self.cds_end = self.cds_right

                self.utr_5 = [self.gene_tx_start, self.cds_start]
                self.utr_3 = [self.cds_end, self.gene_tx_end]

                self.left_pos = self.gene_tx_start - upstream_bases
                self.right_pos = self.gene_tx_end + downstream_bases

            # gene is on - strand
            else:
                self.exon_names = ['Exon%d' % i for i in range(1, len(self.exon_starts) + 1)][::-1]
                self.intron_names = ['Intron%d' % i for i in range(1, len(self.intron_starts) + 1)][::-1]

                self.gene_tx_start = self.table_entry['txEnd']
                self.gene_tx_end = self.table_entry['txStart']

                self.cds_start = self.cds_right
                self.cds_end = self.cds_left

                self.utr_5 = [self.cds_start, self.gene_tx_start]
                self.utr_3 = [self.gene_tx_end, self.cds_end]

                self.left_pos = self.gene_tx_end - downstream_bases
                self.right_pos = self.gene_tx_start + upstream_bases

            if self.left_pos < 1:
                self.left_pos = 1

        else:
            # gene is on + strand
            if self.gene_strand == '+':

                self.gene_tx_start = self.table_entry['txStart']
                self.gene_tx_end = self.table_entry['txEnd']

                self.left_pos = self.gene_tx_start - upstream_bases
                self.right_pos = self.gene_tx_end + downstream_bases
            
            # gene is on - strand
            else:

                self.gene_tx_start = self.table_entry['txEnd']
                self.gene_tx_end = self.table_entry['txStart']
                
                self.left_pos = self.gene_tx_end - downstream_bases
                self.right_pos = self.gene_tx_start + upstream_bases

            if self.left_pos < 1:
                self.left_pos = 1

        # check that these intervals won't collide with other nearby genes
        # raise an error if the selected interval intersects with other genes in the table
        if avoid_collisions:
            transcript_df = load_transcript_table(self.table_path)
            gene_collisions = []
            target_range = range(self.left_pos, self.right_pos)
            for idx, r in transcript_df[transcript_df['chrom'] == self.gene_chrom].iterrows():
                r_gene = r['name2']
                if r_gene != self.gene_name:
                    if (r['txStart'] > self.right_pos) or (r['txEnd'] < self.left_pos):
                        pass
                    elif any(x in target_range for x in range(r['txStart'], r['txEnd'])):
                        gene_collisions.append(r_gene)
            gene_collisions = list(set(gene_collisions))
            assert len(gene_collisions) == 0, 'The selected interval overlaps with these genes: %s.' \
                                              'Please specify an alternative range.' % ', '.join(gene_collisions)

    def get_sequence(self,
                     fasta_dir):
        '''get the genomic dna sequence for this locus'''

        # create a bed file and use bedtools to extract dna sequence
        # gene_bed = self.gene_chrom + ' ' + str(self.left_pos) + ' ' + str(self.right_pos)
        # a = pybedtools.BedTool(gene_bed, from_string=True)
        # chr_fasta = os.path.join(fasta_dir, self.gene_chrom + '.fa')
        # self.gene_seq = open(a.sequence(fi=chr_fasta).seqfn).read().split('\n')[1]

        # Open the FASTA file]
        fasta_file = [os.path.join(fasta_dir, f) for f in os.listdir(fasta_dir) if f.endswith('.fna') | f.endswith('.fa')][0]
        fasta = pysam.FastaFile(fasta_file)

        # Need chromosome mapping
        chroms = [c for c in sorted(fasta.references) if 'NC' in c]
        if len(chroms) != 0:
            chrom_keys = [f'chr{x + 1}' for x in range(len(chroms) - 3)]
            chrom_keys += ['chrX', 'chrY', 'chrM']
            chroms_rev = {v:k for k, v in zip(chrom_keys, chroms)}
            chroms = {k:v for k, v in zip(chrom_keys, chroms)}
            if 'NC' in self.gene_chrom:
                self.gene_chrom = chroms_rev[self.gene_chrom]

            # Get the sequence
            self.gene_seq = fasta.fetch(chroms[self.gene_chrom], self.left_pos, self.right_pos)
        else:
            self.gene_seq = fasta.fetch(self.gene_chrom, self.left_pos, self.right_pos)




def load_transcript_table(transcript_table_path):
    '''lookup gene name in annotation database'''

    try:
        # load transcript table
        transcript_df = pd.read_csv(transcript_table_path, sep='\t', header=0)

        # rename and move some columns
        transcript_df['bin'] = transcript_df['name2']
        transcript_df.rename({'bin': 'GeneName', 'name': 'Transcript_ID'}, axis=1, inplace=True)

    except:
        cols = ["bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart",
                "cdsEnd", "exonCount", "exonStarts", "exonEnds", "score", "name2",
                "cdsStartStat", "cdsEndStat", "exonFrames"]

        transcript_df = pd.read_csv(transcript_table_path, sep='\t', header=None)
        transcript_df.columns = cols
        transcript_df['bin'] = transcript_df['name2']
        transcript_df.rename({'bin': 'GeneName', 'name': 'Transcript_ID'}, axis=1, inplace=True)


    return transcript_df


def gene_lookup(gene_name,
                fasta_dir,
                transcript_id,
                coordinates,
                transcript_table_path,
                transcript_searching):
    
    # Check the gff file
    if transcript_table_path is None:
        # Load from gff gile
        gff_file = os.path.join(fasta_dir, 'genomic.gff')

        # Define column names for GFF
        gff_columns = [
            "seqid", "source", "type", "start", "end",
            "score", "strand", "phase", "attributes"
        ]

        # Read the GFF file, skipping comment lines
        df_all = pd.read_csv(gff_file, sep="\t", comment="#", names=gff_columns, dtype=str)

        # Get the gene id
        df = df_all[df_all['attributes'].str.contains(gene_name)]
        df = df.copy()  # make sure it's a new DataFrame, not a view
        df.loc[:, 'id'] = df['attributes'].str.split(';').str[0]

        df_rna = df[df['attributes'].str.contains('ID=rna-')].reset_index()

        cols = ['GeneName', 'Transcript_ID', 'chrom', 'strand', 'txStart', 'txEnd', 'cdsStart',
                'cdsEnd', 'exonCount', 'exonStarts', 'exonEnds']
        transcript_df = pd.DataFrame(columns=cols)
        transcript_df['Transcript_ID'] = [x.split('=rna-')[1].split(';')[0] for x in df_rna['attributes']]
        transcript_df['GeneName'] = gene_name
        transcript_df['chrom'] = df_rna['seqid']
        transcript_df['strand'] = df_rna['strand']
        transcript_df = transcript_df[transcript_df['Transcript_ID'].str.contains('XM')]

        # Create the table entry
        for i , r in transcript_df.iterrows():
            df_sub = df[df['attributes'].str.contains(r['Transcript_ID'])]
            transcript_df.loc[i, 'txStart'] = int(min(df_sub['start'])) + 1
            transcript_df.loc[i, 'txEnd'] = int(max(df_sub['end'])) + 1

            exon_starts = []
            exon_ends = []
            exon_count = 0
            cds_starts = []
            cds_ends = []
            for j, r2 in df_sub.iterrows():
                if r2['type'] == 'exon':
                    exon_starts.append(int(r2['start']) + 1)
                    exon_ends.append(int(r2['end']) + 1)
                    exon_count += 1
                elif r2['type'] == 'CDS':
                    cds_starts.append(int(r2['start']) + 1)
                    cds_ends.append(int(r2['end']) + 1)

            transcript_df.loc[i, 'exonStarts'] = ','.join([str(x) for x in sorted(exon_starts)])
            transcript_df.loc[i, 'exonEnds'] = ','.join([str(x) for x in sorted(exon_ends)])
            transcript_df.loc[i, 'exonCount'] = exon_count
            transcript_df.loc[i, 'cdsStart'] = min(cds_starts)
            transcript_df.loc[i, 'cdsEnd'] = max(cds_ends)
            transcript_df['exonCount'] = len(df_sub[df_sub['attributes'].str.contains('=exon-')])
    else:
        # load the transcript table
        transcript_df = load_transcript_table(transcript_table_path)
        transcript_id = None if transcript_id == '' else transcript_id

    if transcript_searching == 1:
        '''lookup gene name in annotation database'''

        # for direct input of transcript id
        if transcript_id is not None:
            gene_list = transcript_df[transcript_df['Transcript_ID'] == transcript_id].iloc[:, :9]
            if gene_list.shape[0] == 0:
                print('\nNo transcript entries found. Search again.\n')
                raise SystemExit

            elif gene_list.shape[0] == 1:
                print('\nOne transcript entry successfully found (gene: %s).\n' % (list(gene_list['GeneName']))[0])
                idx = gene_list.index[0]

            elif gene_list.shape[0] > 1:
                gene_name = list(gene_list['GeneName'])[0]
                print('\nMultiple transcript entries found for ID %s (gene: %s). Use the table to select a different entry for this gene.\n' %
                    (transcript_id, gene_name))
                transcript_id = None

        # for transcript id lookup requiring user input
        if transcript_id is None and gene_name is not None:
            # locate gene in table and prompt for input
            gene_list = transcript_df[transcript_df['GeneName'].str.upper() == gene_name.upper()].iloc[:, :9]
            gene_list['idx'] = gene_list.index
            gene_list.index = np.arange(1, len(gene_list) + 1)

            # print the dataframe
            print('%d matching transcript entries found:\n' % gene_list.shape[0])
            with pd.option_context('display.max_rows', None, 'display.max_columns', None, 'display.width', 150):
                print(gene_list)

            # get user selection
            gene_valid = False

            if gene_list.shape[0] > 0:
                while not gene_valid:
                    gene_row_num = int(input('\nChoose a transcript entry from the table above, by row number [%d-%d]: '
                                             % (1, gene_list.shape[0])))

                    if gene_row_num in range(1, gene_list.shape[0] + 1):
                        gene_valid = True
                    else:
                        print('Invalid selection. Provide a row number in the table above.')
            else:
                print('No transcript entries found. Restart program with a different search query.\n')
                raise SystemExit

            # get index of selected entry
            idx = gene_list.loc[gene_row_num, 'idx']

        # get selected gene entry
        gene_entry = transcript_df.loc[idx, :]
        transcript_id = gene_entry['Transcript_ID']
        gene_name = gene_entry['GeneName']
        isoforms = list(transcript_df[transcript_df['GeneName'] == gene_name]['Transcript_ID'])
        print('ID of chosen transcript: %s\n' % transcript_id)

    else:
        '''spacer searching without transcripts'''
            
        chrom = coordinates.split('_')[0]
        coord_start, coord_end = sorted([int(i) for i in coordinates.split('_')[1].split('-')])
        
        gene_entry = table_entry_default()
        gene_entry['GeneName'] = coordinates
        gene_entry['chrom'] = chrom
        gene_entry['strand'] = '+'
        gene_entry['txStart'] = coord_start
        gene_entry['txEnd'] = coord_end
        gene_entry['name2'] = coordinates
        
        transcript_id = gene_entry['Transcript_ID']
        gene_name = gene_entry['GeneName']
        isoforms = gene_entry['Transcript_ID']

    # save gene info to object
    gene_info = GeneInfo(gene_name,
                         transcript_id,
                         isoforms,
                         gene_entry,
                         transcript_table_path,
                         transcript_searching)

    return gene_info

def table_entry_default():
    default_value_list = ['', '', '', '', 0, 0, 0, 0, 0, '', '', 0, '', 0, 0, '']
    data = {0: default_value_list}
    column_names=['GeneName', 'Transcript_ID', 'chrom', 'strand', 'txStart', 'txEnd', 'cdsStart', 'cdsEnd', 'exonCount', 'exonStarts', 'exonEnds', 'score', 'name2', 'cdsStartStat', 'cdsEndStat', 'exonFrames']
    df = pd.DataFrame.from_dict(data, orient='index', columns= column_names)
    return df.loc[0, :]

def validate_region(gene_info,
                    upstream_bases,
                    downstream_bases,
                    avoid_collisions,
                    fasta_dir):
    '''check that the selected search region does not hit other genes and get dna sequence'''

    # record region info
    gene_info.validate(upstream_bases,
                       downstream_bases,
                       avoid_collisions)

    # get genomic dna sequence
    gene_info.get_sequence(fasta_dir)

    return gene_info

