'''
hyperspace
ben demaree 2022
validate input arguments/files at the beginning of the pipeline
'''

def validate_args(args):
    '''check that input arguments conform to constraints'''

    # check that upstream/downstream bases is >=0
    # or, check that tss_window is positive
    assert ((args.upstream_bases >= 0) and (args.downstream_bases >= 0)),\
        'Number of up/downstream bases must be greater than or equal to 0, or TSS window size must be a positive' \
        'integer, if using this option.'

    # if using the TSS window option, print a message indicating this selection
    # otherwise, print up/downstream bases selection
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



    return args
