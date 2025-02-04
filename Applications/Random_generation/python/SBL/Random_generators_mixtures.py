import os
import sys

from SBL import Random_generators
from Random_generators import *

# To record the params of a mixture component
#i################################################################################
# todo: add noise
class Randgen_stairway_slices(Individual_data_generator):
       def __init__(self, centers, nsteps, diam, deltaX, deltaH, noise, n0):

           boxes = []
           widths = []
           npoints = []

           for i in range(0, centers.shape[0]):
               for j in range(0, nsteps):
                   boxes.append( [centers[i][0]+j*deltaX, centers[i][1]+j*deltaH, centers[i][2]] )
                   widths.append( [diam/2,noise*diam,noise*diam] )
                   npoints.append(n0)

           self.m_data = Randgen_mixture_of_uniform_in_box_d(np.array(boxes), np.array(widths), np.array(npoints)).get_data()
           tmp = re.sub(r"\.", "dot", str(noise))
           self.m_ofname = "stairwayslice-S%d-N%d-noise%s.asc" % (centers.shape[0], n0*len(boxes), tmp)


# To record the params of a mixture component
#i################################################################################
class Randgen_mixture_component:
    def __init__(self, line):
        self.options = {}

        # put some defaults, that may be overriden
        self.options['diam'] = 1
        self.options['noise'] = 0

        # extract values of the parameters
        pattern = r'\w+\s*=\s*[^\s]+'
        # pattern = r'\w+\s*=\s*[-+]?[0-9]*\.?[0-9]+(?:,[-+]?[0-9]*\.?[0-9]+)+'

        all = re.findall(pattern, line)
        for pair in all:
            aux  = re.split('=', pair)
            assert(len(aux)==2) # key=value
            self.options[ aux[0] ] = aux[1]
            #print(aux)

        if not 'center' in self.options:
            print("Exiting since center not found in ",line)
            sys.exit()
        self.dim = len( [float(x) for x in self.options['center'].split(",")] )

    def get_diam(self):
        return float(self.options['diam'])

    def get_noise(self):
        return float(self.options['noise'])

    def get_model(self):
        assert('model' in self.options)
        return self.options['model']

    def get_dim(self):
        return self.dim

    def get_center(self):
        assert('center' in self.options)
        # nb returns ndarray with ndim=1
        return np.array( [float(x) for x in self.options['center'].split(",")] )

    def get_width(self):
        assert('width' in self.options)
        # nb returns ndarray with ndim=1
        return np.array( [float(x) for x in self.options['width'].split(",")] )

    def get_variances(self):
        assert('variances' in self.options)
        # nb returns ndarray with ndim=1
        return np.array( [float(x) for x in self.options['variances'].split(",")] )

    def get_covariances(self):
        # xfc to gui: covariances or variances !
        assert(('covariances' in self.options) or ('variances' in self.options))

        if 'variances' in self.options:
               return np.diag( [float(x) for x in self.options['variances'].split(",")] )

        if 'covariances' in self.options:
               return np.array( [float(x) for x in self.options['covariances'].split(",")] ).reshape(self.dim, self.dim)

    def get_num_points(self):
        assert('n' in self.options)
        return int(self.options['n'])

# Mixture of components
#i################################################################################
class Randgen_mixture(Individual_data_generator):
    def __init__(self, specfilepath, ofname=None, generate=True):

        if not os.path.exists(specfilepath):
            print("Could not find file ",specfilepath)
            sys.exit()


        # collect all components
        self.components = []
        self.max_dim = 1
        self.num_samples = 0
        self.m_ofname = ofname

        lines = open(specfilepath).readlines()
        for line in lines:
            if re.search("^#", line):
                continue
            if len(line.strip())==0:
                continue

            compo = Randgen_mixture_component( line.rstrip() )
            self.components.append( compo )
            self.max_dim = max(self.max_dim, compo.get_dim())

        # save dataset
        if not self.m_ofname:
            ab = os.path.split(specfilepath)
            if ab[0] == '':
                ab = ('.', ab[1])
            self.m_ofname = "%s/%s-numCompos%d-dim%d-n%d.asc" % \
                (ab[0], re.sub(r"\.\w{3}", "", ab[1]), len(self.components), self.max_dim, self.num_samples)

        if generate:
            self.generate()
    
    def generate(self):
        # gen datapoints for all components
        dataset = np.zeros(self.max_dim).reshape((1, self.max_dim))
        for i in range(0, len(self.components)):
            compo = self.components[i]
            #pdb.set_trace()
            model = compo.get_model()
            centers = np.array( [compo.get_center()] )
            n = compo.get_num_points(); self.num_samples += n
            dim = compo.get_dim()

            # in which dimension shall we generate samples?
            with_max_dim = None
            if compo.get_dim() < self.max_dim:
                with_max_dim = self.max_dim

            if model == 'boxd':
                widths = np.array( [compo.get_width()] )
                data = Randgen_mixture_of_uniform_in_box_d(centers, widths, [ n ], with_max_dim).get_data()
            elif model == 'crossd':
                diam = compo.get_diam()
                noise = compo.get_noise()
                data = Randgen_cross_d(centers, n, diam, noise, with_max_dim).get_data()
            elif model == 'gaussiand-aa':
                var = compo.get_variances() # vector
                data = Randgen_mixture_of_gaussian_axis_aligned_d(centers, [var], [n], with_max_dim).get_data()
            elif model == 'gaussiand':
                cov = compo.get_covariances() # mat
                data = Randgen_mixture_of_gaussian_generic_d(centers, [n], covariances=[cov], max_dim=with_max_dim).get_data()

            print("Mixture component has shape ", data.shape)
            dataset = np.concatenate( (dataset,data), axis=0)

        self.m_data = dataset[1:,:] # [1: remove first dummy line
        print("Generated dataset has shape ", self.m_data.shape)


    def get_data(self):
        return self.m_data
    def get_ofname(self):
        return self.m_ofname