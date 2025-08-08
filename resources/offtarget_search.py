'''
hyperspace
ben demaree 2022
perform offtarget search and result parsing using casoffinder
'''
import random
import shutil
import pybedtools
import string
import os
import pandas as pd
import subprocess


def run_cas_offinder(spacers,
                     genome,
                     target_pam,
                     casoffinder_path,
                     mm_max=1,
                     dna_bulge=0,
                     checked_trimmed_seq=True,
                     trimmed_seq_len=15,
                     check_promoters=False,
                     promoter_file='hg38_promoters.fa',
                     promoter_ot_window=1000,
                     seed_len=8,
                     seed_mm_max=1):
    """Execute casOffinder to detect off-target sites"""

    rna_bulge = 0

    # Check full genome for off-targets. Use truncated sequences if specified
    genome_paths = [x for x in os.listdir(f"references/genomes/{genome}") if x.endswith('.fa') | x.endswith('.fna')]
    genome_path = [f"references/genomes/{genome}/{genome_paths[0]}"]

    # Create list of sequence lengths to check
    seq_lens = [len(spacers[0].seq)]
    if checked_trimmed_seq:
        seq_lens += [trimmed_seq_len]
        genome_path += [genome_path[0]]

    if check_promoters:
        seq_lens += [seed_len]
        genome = promoter_file.split('_')[0]
        genome_paths = [x for x in os.listdir(f"references/promoters/{genome}") if
                        x.endswith('.fa') | x.endswith('.fna')]
        genome_path += [f"references/promoters/{genome}/{genome_paths[0]}"]


    for path, seq_len in zip(genome_path, seq_lens):

        print(f"Running casoffinder on {seq_len}nt sequences on {path}")
        promoters = True if 'promoter' in path.split('/')[-1] else False

        # Write the input sheet
        sequences = {s.id:s.seq[:seq_len] for s in spacers}

        file_id = ''.join(random.choices(string.ascii_letters + string.digits, k=8))
        input_filepath = os.path.join(f'/tmp/casoff-input-{file_id}.txt')
        output_filepath = os.path.join(f'/tmp/casoff-output-{file_id}.txt')
        header = target_pam + ''.join(['N' for __ in range(seq_len)])

        with open(input_filepath, "w") as f:
            f.write(f"{path}\n")
            f.write(f"{header} {dna_bulge} {rna_bulge}\n")

        with open(input_filepath, "a") as f:
            for k, v in sequences.items():
                line = f"{target_pam + v} {mm_max} {k}"
                f.write(f"{line}\n")

        # Run cas offinder
        cmd = [f"{os.path.join(casoffinder_path, './cas-offinder')}",
               f"{input_filepath}",
               f"G",
               f"{output_filepath}"]
        process = subprocess.Popen(cmd,
                                   stdout=subprocess.PIPE,
                                   text=True)
        for line in process.stdout:
            print(line, end="")

        if process.stderr is not None:
            print(f"Error running cas-offinder {process.stderr}")

        # Return output
        usecols = ['#Id', 'DNA', 'Mismatches', 'Location']
        df = pd.read_csv(output_filepath, sep='\t', skiprows=1, usecols=usecols)
        mms = sorted(df['Mismatches'].unique())

        # Trim to promoter window
        if promoters:
            df['Location'] = -(df['Location'] - 3000)
            df = df[df['Location'].abs() <= promoter_ot_window]
            
            # Ensure no mismatches in the PAM
            df['pam'] = [x[:len(target_pam)] for x in df['DNA']]
            df = df[~df['pam'].str.contains(r'[gatc]', regex=True)]

        # Pre-compute mismatch counts for all spacers at once
        mismatch_counts = df.groupby('#Id')['Mismatches'].value_counts().unstack(fill_value=0)

        # Assign to spacers
        for spacer in spacers:
            spacer_id = spacer.id
            spacer.ot_pam = target_pam

            if not promoters:
                for mm in mms:
                    colname = f'ot_{seq_len}nt_{mm}bp'
                    counts = mismatch_counts.loc[spacer_id, mm] if spacer_id in mismatch_counts.index else 0
                    counts = counts - 1 if mm == 0 else counts
                    setattr(spacer, colname, counts)
            else:
                colname = f'ot_seed_promoter_hits'
                counts = mismatch_counts.loc[spacer_id] if spacer_id in mismatch_counts.index else 0
                setattr(spacer, colname, counts-1)

        shutil.rmtree(input_filepath, ignore_errors=True)
        shutil.rmtree(output_filepath, ignore_errors=True)

    return df

