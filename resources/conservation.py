'''
hyperspace
ben demaree 2022
check spacer conservation among common species
'''

import math
import os
import subprocess
from resources import extract_spacers
from concurrent.futures import ProcessPoolExecutor, as_completed


def check_conservation(spacers,
                       cons_genome,
                       genome_idx,
                       gene_name,
                       pam,
                       search_window,
                       max_mismatches,
                       cpu_cores):
    '''Check conservation against a target genome'''

    cons_dir = os.path.join('references', 'genomes', cons_genome)

    # Check for files
    fa_file = [os.path.join(cons_dir, f) for f in os.listdir(cons_dir) if f.endswith('.fna')]
    if len(fa_file) == 0:
        raise ValueError(f"Did not find a .fna fasta file in {cons_dir} ")
    elif len(fa_file) > 1:
        raise ValueError(f"Multiple .fna files found in {cons_dir} ")
    else:
        fai_file = [os.path.join(cons_dir, f) for f in os.listdir(cons_dir) if f.endswith('.fai')]
        if len(fai_file) == 0:
            print(f"Generating .fai file for {fa_file[0]}")
            cmd = f"samtools faidx {fa_file[0]}"
            result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
            if result.returncode != 0:
                raise RuntimeError(f"Error generating .fai file for {fa_file[0]}")
        fa_file = fa_file[0]

    gff_file = [os.path.join(cons_dir, f) for f in os.listdir(cons_dir) if f.endswith('.gff')]
    if len(gff_file) == 0:
        raise ValueError(f"Did not find a .gff genomic features file in {cons_dir} ")
    elif len(gff_file) > 1:
        raise ValueError(f"Multiple .gff genomic features files found in {cons_dir} ")
    else:
        gff_file = gff_file[0]

    # Find gene coordinates in the NHP/mouse genome
    cmd = f"grep -iE 'Name={gene_name}|gene_name \"{gene_name}\"|gene_id \"{gene_name}\"' {gff_file}"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    output = result.stdout.strip().split('\n')
    if len(output) == 0:
        raise ValueError(f"Could not find a gene match for {gene_name} in genome{cons_genome}")
    elif len(output) > 1:
        raise ValueError(f"Found {len(output)} gene matches for {gene_name} in genome {cons_genome}")
    else:
        chrom = output[0].split('\t')[0]
        start = int(output[0].split('\t')[3])
        end = int(output[0].split('\t')[4])

    cmd = f"samtools faidx {fa_file} {chrom}:{int(max(1, start - search_window))}-{int(end + search_window)}"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    cons_sequence = ''.join(result.stdout.strip().split('\n')[1:]).upper()

    target_sequences = [pam + s.seq for s in spacers]
    matches = search_targets_with_mismatches_parallel(cons_sequence,
                                                      target_sequences,
                                                      max_mismatches,
                                                      cpu_cores)

    # Sort the target sequences
    matches = sorted(matches, key=lambda x: x['index'])

    # Add results to the spacer objects
    pam_len = len(pam)
    for spacer, match in zip(spacers, matches):
        setattr(spacer, f'cons{genome_idx+1}_genome', cons_genome)

        # Check full sequence
        if match['mismatches'] == 0:
            setattr(spacer, f'cons{genome_idx+1}_conserved', True)
        else:
            setattr(spacer, f'cons{genome_idx+1}_conserved', False)

        # Check just the PAM
        pam_mismatches = sum(1 for c in match['matched_sequence'][:pam_len] if c.islower())
        if pam_mismatches == 0:
            setattr(spacer, f'cons{genome_idx+1}_pam_conserved', True)
        else:
            setattr(spacer, f'cons{genome_idx+1}_pam_conserved', False)

        # Assign remaining values
        setattr(spacer, f'cons{genome_idx + 1}_surrogate_mm', match['mismatches'])
        setattr(spacer, f'cons{genome_idx + 1}_surrogate_pam', match['matched_sequence'][:pam_len])
        setattr(spacer, f'cons{genome_idx + 1}_surrogate_seq', match['matched_sequence'][pam_len:])

    return spacers


def match_with_mismatches(tmpl_subseq,
                          target,
                          max_mismatches):
    mismatches = 0
    match_str = []
    for t_base, s_base in zip(target, tmpl_subseq):
        if t_base == 'N':
            match_str.append(s_base)
        elif t_base == s_base:
            match_str.append(s_base)
        else:
            mismatches += 1
            match_str.append(s_base.lower())
            if mismatches > max_mismatches:
                return None
    return ''.join(match_str), mismatches


def process_batch(template,
                  batch_data,
                  max_mismatches):
    results = []
    for index, target in batch_data:
        target = target.upper()
        t_len = len(target)
        result = {
            'target': target,
            'index': index,
            'orientation': '',
            'match_start': '',
            'mismatches': '',
            'matched_sequence': ''
        }

        # Forward strand
        for i in range(len(template) - t_len + 1):
            window = template[i:i + t_len]
            match_result = match_with_mismatches(window, target, max_mismatches)
            if match_result:
                matched_seq, mismatches = match_result
                result.update({
                    'orientation': 'forward',
                    'match_start': i,
                    'mismatches': mismatches,
                    'matched_sequence': matched_seq
                })
                break
        else:
            # Reverse strand
            rev_target = extract_spacers.rc(target)
            for i in range(len(template) - t_len + 1):
                window = template[i:i + t_len]
                match_result = match_with_mismatches(window, rev_target, max_mismatches)
                if match_result:
                    matched_seq, mismatches = match_result
                    matched_seq_rc = extract_spacers.rc(matched_seq)
                    result.update({
                        'orientation': 'reverse',
                        'match_start': i,
                        'mismatches': mismatches,
                        'matched_sequence': matched_seq_rc
                    })
                    break

        results.append(result)
    return results


def search_targets_with_mismatches_parallel(template,
                                            targets,
                                            max_mismatches=0,
                                            cpu_cores=1):
    template = template.upper()

    # Attach original index to each target
    indexed_targets = list(enumerate(targets))

    # Split targets into batches
    chunk_size = math.ceil(len(indexed_targets) / cpu_cores)
    target_batches = [indexed_targets[i:i + chunk_size] for i in range(0, len(indexed_targets), chunk_size)]

    results = []
    with ProcessPoolExecutor(max_workers=cpu_cores) as executor:
        futures = [executor.submit(process_batch, template, batch, max_mismatches) for batch in target_batches]
        for future in as_completed(futures):
            results.extend(future.result())

    return results
