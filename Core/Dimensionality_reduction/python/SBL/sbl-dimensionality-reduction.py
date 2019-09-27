
import Dimensionality_reduction
import argparse
parser = argparse.ArgumentParser()
parser.add_argument("-f", help="Point cloud file")
args = parser.parse_args()
infile=args.f
print(infile)
Dimensionality_reduction.Rendering3d(infile)
