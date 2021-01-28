from math import pi

import numpy as np
import pandas as pd
from matplotlib import rc
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import matplotlib.cm as cm

##\sbl_add_package_main_class{Genetrank,SBL::SBL_Genetrank_gene_radar_scatter_plot::Genetrank_gene_radar,
##                            Class for the generation of a gene scatter plot,
##                            Class for the generation of a gene scatter plot from a gene\, a pandas Data Frame containing the by-target results to plot\, and the normalization guide and color map for the background
##}
class Genetrank_gene_radar:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, gene, target_results, background_norm, background_cmap, background_color_using='max', y_range=None, markers=['o', 'o'], marker_colors=['g', 'b'], ax=None):
        self.gene = gene
        self.target_results = target_results
        self.markers = markers
        self.marker_colors = marker_colors

        self.background_norm = background_norm
        self.background_cmap = background_cmap

        self.angles = self.get_spoke_angles()

        if y_range is None:
            self.y_min = min([self.target_results[col].min() for col in self.target_results.columns]) - 0.5
            self.y_max = max([self.target_results[col].max() for col in self.target_results.columns]) + 0.5
        elif type(y_range) is tuple and len(y_range) == 2:
            self.y_min = y_range[0]
            self.y_max = y_range[1]

        self.ax = ax
        if ax is None:
            self.ax = plt.subplot(111, polar=True)

        # Make first spoke be on top
        self.ax.set_theta_offset(pi/2)
        self.ax.set_theta_direction(-1)

        self.target_results_max = self.target_results.max(axis=1)
        self.target_results_min = self.target_results.min(axis=1)

    ## @}
    ## \name Internal Methods
    ## @{

    ## Get the angles for the spokes as a list.
    def get_spoke_angles(self):
        N = len(self.target_results.index)
        return [n / float(N) * 2 * pi for n in range(N)]

    ## Convert from radians to degrees
    def radians_to_degrees(self, angle):
        return angle*180/pi

    ## @}
    ## \name Presentation
    ## @{

    ## Create the plot
    def plot(self):
        # Create spokes with labels + add dashed value lines
        self.ax.set_thetagrids(list(map(self.radians_to_degrees, self.angles)), labels=self.target_results.index, fontsize=3, color='lightgray')
        self.ax.grid(linestyle='--')
        self.ax.set_axisbelow(True) # ???

        self.ax.set_ylim(self.y_min, self.y_max)
        self.ax.set_yticklabels([])

        artists = []
        for column, marker, color in zip(self.target_results.columns, self.markers, self.marker_colors):
            values = self.target_results[column].to_list()

            artist, = self.ax.plot(self.angles, values, color + marker, label=column, markersize=1)
            artists.append(artist)

        self.ax.set_title(
                '%s\n[%.2f, %.2f]' % 
                    (
                        self.gene, 
                        min([self.target_results[col].min() for col in self.target_results.columns]),
                        max([self.target_results[col].max() for col in self.target_results.columns])
                    ),
                fontdict={
                    'fontsize': 15
                    })

        self.ax.set_facecolor(self.background_cmap(self.background_norm(self.target_results_max.max())))

        return artists

    ## Present the plot using matplotlib
    def show(self):
        self.plot()
        plt.legend()
        plt.show()

    ## Save the plot to a file
    def save(self, outputfile_name='gene_radar.pdf', format='pdf'):
        self.plot()
        plt.legend()
        plt.savefig(outputfile_name, format=format)

    ## @}

##\sbl_add_package_main_class{Genetrank, SBL::SBL_PPIN_gene_radar_scatter_plot::PPIN_gene_radar_scatter_plot,
##                            Class for the generation of a gene radar scatter plotl,
##                            Class for the generation of a gene radar scatter plot from a Pandas DataFrame containing the pairwise data\, and receiving as an extra input the gene-wise logFC x logCPM data that is used to scatter the gene radars
##}
class Genetrank_gene_radar_scatter_plot:
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, dimensions, logFC_logCPM_df, pairwise_results_df, cmap, radar_y_range=None, genes_to_save=None, individual_file_name_format=None):
        self.dimensions = dimensions
        self.figure = plt.figure(figsize=dimensions)

        self.logFC_logCPM_df = logFC_logCPM_df
        self.pairwise_results_df = pairwise_results_df

        font = {'family' : 'normal',
                'weight' : 'bold',
                'size'   : 150}

        rc('font', **font)

        self.x_min = self.logFC_logCPM_df['logCPM'].min() - 1
        self.x_max = self.logFC_logCPM_df['logCPM'].max() + 1
        self.y_min = self.logFC_logCPM_df['logFC'].min() - 1
        self.y_max = self.logFC_logCPM_df['logFC'].max() + 1
        self.ax = self.figure.add_subplot(111)
        self.ax.set_xlim(self.x_min, self.x_max)
        self.ax.set_ylim(self.y_min, self.y_max)
        self.ax.set_xlabel('logCPM')
        self.ax.set_ylabel('logFC')
        self.ax.set_title('Gene Radar Scatter')

        self.cmap = cmap
        self.norm = self.get_norm()

        plt.colorbar(cm.ScalarMappable(norm=self.norm, cmap=self.cmap), ax=self.ax)
        self.plot_radars(radar_y_range=radar_y_range, genes_to_save=genes_to_save, file_name_format=individual_file_name_format)

    ## @}
    ## \name Internal Methods
    ## @{

    ## Get the matplotlib.colors.Normalize object to be used for the gene background color normalization
    def get_norm(self, threshold_top=None, threshold_bottom=None):
        pairwise_maxes = self.pairwise_results_df.drop(['Source', 'Target'], axis=1).max(axis=1)
        pairwise_mins = self.pairwise_results_df.drop(['Source', 'Target'], axis=1).min(axis=1)

        if threshold_top is None:
            threshold_top = pairwise_maxes.max()
        if threshold_bottom is None:
            threshold_bottom = pairwise_mins.min()

        return colors.Normalize(vmin=pairwise_mins[pairwise_mins > threshold_bottom].min(), vmax=pairwise_maxes[pairwise_maxes < threshold_top].max())

    ## Get the subax to be used for a specific gene radar
    def get_gene_radar_subax(self, x, y, r):
        box = self.ax.get_position()
        width = box.width
        height = box.height

        in_ax_position = self.ax.transAxes.transform([x, y])
        trans_figure = self.figure.transFigure.inverted()
        in_fig_position = trans_figure.transform(in_ax_position)
        x = in_fig_position[0]
        y = in_fig_position[1]
        width *= r
        height *= r

        subax = self.figure.add_axes([x,y,width,height], polar=True)
        x_labelsize = subax.get_xticklabels()[0].get_size()
        y_labelsize = subax.get_yticklabels()[0].get_size()
        x_labelsize *= r**0.5
        y_labelsize *= r**0.5
        subax.xaxis.set_tick_params(labelsize=x_labelsize)
        subax.yaxis.set_tick_params(labelsize=y_labelsize)

        return subax

    ## @}
    ## \name Presentation
    ## @{

    ## Produce the scatter plot of the gene radars as markers
    def plot_radars(self, radar_y_range=None, genes_to_save=None, file_name_format=None):
        for gene, target_scores in self.pairwise_results_df.groupby('Source'):
            try:
                gene_logFC = self.logFC_logCPM_df.loc[gene, 'logFC']
                gene_logCPM = self.logFC_logCPM_df.loc[gene, 'logCPM']
            except:
                print('Gene %s not found in logFC x logCPM data.' % gene)

            x = (gene_logCPM - self.x_min) / (self.x_max - self.x_min)
            y = (gene_logFC - self.y_min) / (self.y_max - self.y_min)

            subax = self.get_gene_radar_subax(x, y, r=0.015)

            target_scores = target_scores.loc[:, target_scores.columns != 'Source'].set_index('Target')
            gene_radar = Genetrank_gene_radar(gene, target_scores, self.norm, self.cmap, ax=subax, y_range=radar_y_range)
            gene_radar.plot()

            if genes_to_save is not None and gene in genes_to_save:
                extent = subax.get_window_extent().transformed(self.figure.dpi_scale_trans.inverted())
                self.figure.savefig(file_name_format % gene, bbox_inches=extent.expanded(2, 2))

    ## Save the gene radar scatter plot to a file
    def save(self, outputfile_name='gene_radar_scatter_plot.pdf', format='pdf'):
        self.figure.savefig(outputfile_name, format=format)
    
    ## Close the figure associated with this radar scatter plot (in order to free memory, renders the object useless)
    def close(self):
        plt.close(self.figure)

    ## @}
