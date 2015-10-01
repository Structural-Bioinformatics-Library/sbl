#!/usr/bin/python
__author__ = 'alheriti'

import ddbc_commons as cm


if __name__ == "__main__":
    from optparse import OptionParser

    parser = OptionParser()
    parser.add_option('-f', '--file-prefix', dest='filePrefix', help='file prefix', default=None)
    parser.add_option('-s', '--special-points', dest='specialFname', help='special points filename', default=None)
    parser.add_option('-l', '--use-lrmsd', action='store_true',
                      dest='useLRMSD', help='use lrmsd as metric for mds, otherwise euclidean', default=False)
    parser.add_option('-n', '--subsample', dest='subsample', type='int',
                      help='subsample [default: %default]', default=None)


    (options, args) = parser.parse_args()

    cm.mds_fromFile(options.filePrefix, cm.euclidean_dist_square, options.subsample, options.specialFname, n_jobs=3)
