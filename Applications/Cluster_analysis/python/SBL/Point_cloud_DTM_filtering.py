import sys
import os
import re
import pdb
import numpy as np
import matplotlib.pyplot as plt

from gudhi import AlphaComplex
from gudhi import point_cloud
from gudhi.point_cloud.dtm import DistanceToMeasure, DTMDensity

def get_rgb(minimum, maximum, value):
    minimum, maximum = float(minimum), float(maximum)
    halfmax = (maximum - minimum)/2
    ratio = (value-minimum) / halfmax
    b = int(max(0, 255*(1 - ratio))) # decreases from 255 to zero
    r = int(max(0, 255*(ratio - 1))) # increases from 0 to 255
    g = 255 - b - r
    # return [r, g, b]
    return [b, g, r]

"""
This class uses the distance to measure (DTP) to filter a point cloud.
"""
class Point_cloud_DTM_filtering:

    def __init__(self, ifpath, points_input_np, nng_k, dtm_rel_threshold, quiet=True, blind=True):
        self.ifpath = ifpath
        self.points_input_np = points_input_np
        (n,d) = points_input_np.shape
        assert(d == 3)

        # result of the filtering
        self.points_output_np = None
        self.selected_rgb = []

        self.ifpath = ifpath
        self.nng_k = nng_k
        self.dtm_rel_threshold = dtm_rel_threshold
        self.quiet=quiet
        self.blind = blind

    def get_points_input_np(self):
        return self.points_input_np

    def get_points_output_np(self):
        return self.points_output_np

    # ply file format: https://paulbourke.net/dataformats/ply/
    # write a ply file with rgb colors
    @staticmethod
    def save_filtered_pc(ofpath, points_output_np, selected_rgb):
        fp = open(ofpath, "w")

        header = "ply\nformat ascii 1.0\nelement vertex %s\n" % len(points_output_np)
        header += "property float x\nproperty float y\nproperty float z\n"
        header += "property uchar red\nproperty uchar green\nproperty uchar blue\n"
        header += "end_header\n"
        fp.write(header)

        for i in range(0, len(points_output_np)):
            line = " ".join([str(x) for x in points_output_np[i]])
            rgb = " ".join([str(x) for x in  selected_rgb[i]])
            fp.write(line + " " + rgb + "\n")
        fp.close()

        msg = "\tDumped %s with %s points" % (ofpath, len(points_output_np))
        print(msg)


    # Comptue DTM and filter points
    # Store them into the np.array self.pts_filtered_np
    # The dtm.transform() calls knn.fit(), which returns a n x k array,
    # with the indices of the k NN, of the distances -- depending on the option
    # Then, see DistanceToMeasure.transform():
    # distances = distances ** self.q
    # dtm = distances.sum(-1) / self.k
    # dtm = dtm ** (1.0 / self.q)
    def filter_pc_with_dtm(self):
        if not self.quiet:
            print("\nRunning DTM estimation and filtering")
        dtm = DistanceToMeasure(self.nng_k, implementation="ckdtree", normalize=True)
        # now call functions on this instance
        distances = dtm.fit_transform(self.points_input_np)
        assert(len(self.points_input_np) == len(distances))

        val_min = min(distances); val_max = max(distances)
        val_threshold = val_min + self.dtm_rel_threshold*(val_max-val_min)
        msg = "\tMin and max values for dtm are %.2f %.2f" % (val_min, val_max);
        if not self.quiet:
            print(msg)
        msg = "\tRelative discard threshold  and value are %.2f %.2f" % (self.dtm_rel_threshold, val_threshold);
        if not self.quiet:
            print(msg)

        if not self.blind:
            plt.hist(distances, bins='auto')
            plt.title("Hist. of dtm transform")
            plt.show()

        selected_pts = []


        for i in range(0, len(distances)):
            # large distance ratio: skip point
            r = (distances[i]-val_min)/(val_max-val_min) # in 0..1
            if r > self.dtm_rel_threshold:
                continue

            # save this point and record the rgb
            selected_pts.append( self.points_input_np[i] )
            self.selected_rgb.append( get_rgb(val_min, val_max, distances[i]) )

        self.points_output_np = np.array(selected_pts)
        #weights = np.zeros(len(selected_pts))

        # prepare output filepath
        aux = os.path.split(self.ifpath) # ("a/b", "toto.txt")
        tinfo = re.sub(r"\.", "dot", str(self.dtm_rel_threshold))
        ofpath = "%s/%s-dtm-%s-k%s.ply"  % (aux[0], re.sub(r"\.\w*", "", aux[1]), tinfo, self.nng_k)


    def save_filtered_PC(self):
        Point_cloud_DTM_filtering.save_filtered_pc(ofpath, self.points_output_np, self.selected_rgb)

    def get_points_input_np(self):
        return self.points_input_np

    def get_points_output_np(self):
        return self.points_output_np
