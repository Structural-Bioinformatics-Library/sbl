from math import pi

import numpy as np
import pandas as pd
from matplotlib import rc
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import matplotlib.cm as cm

class PPIN_gene_radar:
    def __init__(self, gene, target_results, background_norm, background_cmap, background_color_using='max', y_range=None, markers=['o', 'x'], marker_colors=['g', 'b'], ax=None):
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

    def get_spoke_angles(self):
        N = len(self.target_results.index)
        return [n / float(N) * 2 * pi for n in range(N)]

    def radians_to_degrees(self, angle):
        return angle*180/pi

    def plot(self):
        # Create spokes with labels + add dashed value lines
        self.ax.set_thetagrids(list(map(self.radians_to_degrees, self.angles)), labels=self.target_results.index, fontsize=7, color='lightgray')
        self.ax.grid(linestyle='--')
        self.ax.set_axisbelow(True) # ???

        self.ax.set_ylim(self.y_min, self.y_max)

        artists = []
        for column, marker, color in zip(self.target_results.columns, self.markers, self.marker_colors):
            values = self.target_results[column].to_list()

            artist, = self.ax.plot(self.angles, values, color + marker, label=column, markersize=4)
            artists.append(artist)

        self.ax.set_title(self.gene,
                fontdict={
                    'fontsize': 15
                    })

        self.ax.set_facecolor(self.background_cmap(self.background_norm(self.target_results_max.max())))

        return artists

    def show(self):
        self.plot()
        plt.legend()
        plt.show()

    def save(self, outputfile_name='gene_radar.pdf', format='pdf'):
        self.plot()
        plt.legend()
        plt.savefig(outputfile_name, format=format)

class PPIN_gene_radar_scatter_plot:
    def __init__(self, dimensions, logFC_logCPM_df, pairwise_results_df, cmap):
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
        self.plot_radars()

    def get_norm(self, threshold_top=None, threshold_bottom=None):
        pairwise_maxes = self.pairwise_results_df.drop(['Source', 'Target'], axis=1).max(axis=1)
        pairwise_mins = self.pairwise_results_df.drop(['Source', 'Target'], axis=1).min(axis=1)

        if threshold_top is None:
            threshold_top = pairwise_maxes.max()
        if threshold_bottom is None:
            threshold_bottom = pairwise_mins.min()

        return colors.Normalize(vmin=pairwise_mins[pairwise_mins > threshold_bottom].min(), vmax=pairwise_maxes[pairwise_maxes < threshold_top].max())

    def plot_radars(self):
        for gene, target_scores in self.pairwise_results_df.groupby('Source'):
            try:
                gene_logFC = self.logFC_logCPM_df.loc[gene, 'logFC']
                gene_logCPM = self.logFC_logCPM_df.loc[gene, 'logCPM']
            except:
                print('Gene %s not found in logFC x logCPM data.' % gene)

            x = (gene_logCPM - self.x_min) / (self.x_max - self.x_min)
            y = (gene_logFC - self.y_min) / (self.y_max - self.y_min)

            subax = self.get_gene_radar_subax(x, y, r=0.01)

            target_scores = target_scores.loc[:, target_scores.columns != 'Source'].set_index('Target')
            gene_radar = PPIN_gene_radar(gene, target_scores, self.norm, self.cmap, ax=subax)
            gene_radar.plot()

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

    def save(self, outputfile_name='gene_radar_scatter_plot.pdf', format='pdf'):
        self.figure.savefig(outputfile_name, format=format)
