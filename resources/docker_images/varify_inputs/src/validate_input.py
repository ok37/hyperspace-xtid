'''
hyperspace
ben demaree 2022
validate input arguments/files at the beginning of the pipeline
'''

def validate_args(args):
    '''check that input arguments conform to constraints'''

    # check that upstream/downstream bases is >=0
    # or, check that tss_window is positive
    assert ((args.upstream_bases >= 0) and (args.downstream_bases >= 0)) or args.tss_window >= 1,\
        'Number of up/downstream bases must be greater than or equal to 0, or TSS window size must be a positive' \
        'integer, if using this option.'

    # if using the TSS window option, print a message indicating this selection
    # otherwise, print up/downstream bases selection
    if args.tss_window >= 1:
        print('Using TSS window as a design parameter (+/- %s bp).\n' % args.tss_window)
    else:
        print('Using upstream/downstream bases as a design parameter (%s upstream, %s downstream).' % (args.upstream_bases,
                                                                                                       args.downstream_bases))
    # for start and end coordinate option, validate the coordinates
    if args.start_coord != -1:
        assert args.start_coord >= 1, 'Start coordinate must be greater than 0!'
        print('Using region start coordinate: %s.' % args.start_coord)
    if args.end_coord != -1:
        assert args.end_coord >= 1, 'End coordinate must be greater than 0!'
        print('Using region end coordinate: %s.' % args.end_coord)
    if (args.start_coord != -1) and (args.end_coord != -1):
        assert args.start_coord <= args.end_coord, 'Selected start coordinate must be <= end coordinate!'

    # check the pam sequence
    args.pam = args.pam.upper()
    assert len([b for b in args.pam if b not in 'ATCGN']) == 0,\
        'Invalid PAM. Check that the PAM sequence contains only A,T,C,G,N characters.'

    # check that last_n bases for ot counting is >0
    assert args.last_n > 0, 'Last N bases parameter (last_n) must be greater than 0.'

    # check that at least one of gene name or transcript id are provided (but not both)
    assert (args.gene_name is not None) or (args.transcript_id is not None), \
        'Please provide either a gene name or transcript ID.'
    assert not ((args.gene_name is not None) and (args.transcript_id is not None)), \
        'Please provide either a gene name or transcript ID (but not both).'

    # check that spacer cloning prefixes only contain A, T, C, G bases
    assert (len([b for b in args.spacer_cloning_prefix_top.upper() if b not in 'ATCG']) == 0) and \
           (len([b for b in args.spacer_cloning_prefix_bottom.upper() if b not in 'ATCG']) == 0), \
        'Spacer cloning oligo prefixes may only contain A,T,C,G bases.'

    return args
