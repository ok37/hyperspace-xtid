'''
hyperspace
ben demaree 2022
generate output reports and figures
'''

import tempfile
import os
import operator
os.environ['MPLCONFIGDIR'] = tempfile.mkdtemp()
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib_venn
import numpy as np
import dna_features_viewer as dfv
import pybedtools
import copy
import pandas as pd
from datetime import datetime

# set output directory
out_dir = '/out/'

def rename_spacers(spacers,
                   gene_info,
                   spacer_id_format,
                   override_ids):
    '''rename spacers according to selected formatting options'''

    # change spacer naming format
    if spacer_id_format == 'target_decimal':
        pass
    elif spacer_id_format == 'gene_decimal':
        for s in spacers:
            s.id = gene_info.gene_name + '.' + str(int(s.id.split('.')[1]) + 1)
    elif spacer_id_format == 'HS':
        for s in spacers:
            s.id = 'HS-' + s.id.replace('.', '-')

    # override spacer names with benchling names, if selected
    if override_ids:
        spacer_ids = [s.id for s in spacers]
        spacer_count = 0
        for s in spacers:
            if s.on_benchling:
                s.id = s.benchling_id
            else:
                s.id = spacer_ids[spacer_count]
                spacer_count += 1

    # save the surrogate spacer information to a new dictionary for export
    surrogates = {}
    for s in spacers:
        #print(f'Output_plot, attr check for s.surrogates is: {hasattr(s, "surrogates")}')
        if hasattr(s, 'surrogates'):
            surrogates[s.id] = copy.deepcopy(s.surrogates)
            del s.surrogates

    return surrogates

def spacer_table(spacers,
                 gene_info,
                 prefix,
                 output_summary,
                 output_directory):
    '''output a report table in excel format with all spacer parameters'''

    cols_to_drop = ["in_intron", "intron_fraction", "in_cds", "in_5_utr", "utr_5_fraction",
                    "in_3_utr", "utr_3_fraction","in_ccre", "in_genehancer_de", "nearest_genes",
                    "distance_to_nearest_genes", "gene_collision"]

    # reformat spacer attributes
    for s in spacers:

        # cleanup spacer attribute entries by removing brackets and quotes
        for attr in s.__dict__:
            x = getattr(s, attr)
            if isinstance(x, list):
                if len(x) > 1:
                    setattr(s, attr, ', '.join([str(e) for e in x]))
                elif len(x) == 1:
                    setattr(s, attr, x[0])
                else:
                    setattr(s, attr, '')

        # reformat ot matrix
        if hasattr(s, 'ot_matrix'):
            s.ot_matrix = np.array2string(s.ot_matrix.astype(int), separator=',').replace(' ', '').replace('\n', '')

    # add spacer objects to pandas dataframe
    spacer_df = pd.DataFrame([s.__dict__ for s in spacers])

    # reorder/remove columns
    # set id column to index
    spacer_df.index = spacer_df['id']
    spacer_df.index_name = 'ID'
    spacer_df.drop(columns=['id'], inplace=True)

    # remove repeats_bp column - it's not informative
    spacer_df.drop(columns=['repeats_bp'], inplace=True)

    # modify start/end coordinates for bed format
    spacer_df['start'] = spacer_df['start'] - 1
    spacer_df.rename(columns={'start': 'start_bed',
                              'end': 'end_bed',
                              'coords': 'coords_ucsc'},
                     inplace=True)

    # drop columns
    spacer_df = spacer_df.drop(columns=cols_to_drop)

    # save dataframe to csv and excel file
    spacer_df.to_csv(output_directory + '/' + prefix + 'spacer_report.csv')
    excel_outfile = output_directory + '/' + prefix + 'spacer_report.xlsx'

    # setup excel writer
    writer = pd.ExcelWriter(excel_outfile, engine='xlsxwriter')
    spacer_df.to_excel(writer,
                       index=True,
                       sheet_name=gene_info.gene_name)

    # get the xlsxwriter workbook and worksheet objects
    workbook = writer.book
    worksheet = writer.sheets[gene_info.gene_name]

    # set the column width and format
    text_format = workbook.add_format({'num_format': '@'})
    worksheet.set_row(0, 60)
    worksheet.set_column(0, 0, 8, text_format)
    worksheet.set_column(1, 1, 24)
    worksheet.set_column(2, spacer_df.shape[1], 12)
    worksheet.freeze_panes(1, 1)
    worksheet.autofilter(0, 0, spacer_df.shape[0], spacer_df.shape[1] - 1)

    # write a second sheet - hyperspace parameters
    param_sheet = workbook.add_worksheet('Hyperspace Parameters')
    row = 0
    for line in output_summary.split('\n'):
        param_sheet.write(row, 0, line)
        param_sheet.write(row, 0, line)
        row += 1

    #writer.save()
    writer.close()

def summary_report(spacers,
                   prefix,
                   args,
                   gene_info,
                   start_time,
                   ascii_logo,
                   pipeline_version):
    '''print a run summary report to file'''

    # create output file
    output_file = open(args.output_directory + '/' + prefix + 'run_summary_report.txt', 'w')

    # create output string
    output = ''

    # write header
    output_file.write(ascii_logo+'\n')

    # add pipeline version
    output += 'Version: ' + pipeline_version + '\n'

    # write start/end time and elapsed time
    start_time_formatted = start_time.strftime('%d-%b-%Y (%H:%M:%S)')
    end_time = datetime.now()
    end_time_formatted = end_time.strftime('%d-%b-%Y (%H:%M:%S)')
    elapsed_time_secs = (end_time - start_time).total_seconds()
    elapsed_time_mins = elapsed_time_secs / 60

    output += 'Start time: '+start_time_formatted+'\n'
    output += 'End time: '+end_time_formatted+'\n'
    output += 'Elapsed time: '+'{:.1f}'.format(elapsed_time_mins)+' mins\n'

    # write inputs
    output += '\n### INPUTS ###\n'
    inputs = vars(args)
    for x in inputs:
        output += x+': '+str(inputs[x])+'\n'

    # write gene info
    output += '\n### GENE INFO ###\n'
    output += 'Gene name: %s\n' % gene_info.gene_name
    output += 'Transcript ID: %s\n' % gene_info.transcript_id
    output += 'Chr: %s\n' % gene_info.gene_chrom
    output += 'Left position: %s\n' % gene_info.left_pos
    output += 'Right position: %s\n' % gene_info.right_pos
    output += 'Strand: %s\n' % gene_info.gene_strand

    # write output spacer metrics
    output += '\n### OUTPUTS ###\n'
    output += 'Total # spacers found: %s\n' % len(spacers)
    output += '# duplicate spacers in region: %s\n' % len([s for s in spacers if s.duplicate_in_region])
    output += '# valid spacers: %s\n' % (len(spacers) - len([s for s in spacers if s.duplicate_in_region]))

    # write header and content
    output_file.write(ascii_logo + '\n')
    output_file.write(output)

    output_file.close()

    return output
