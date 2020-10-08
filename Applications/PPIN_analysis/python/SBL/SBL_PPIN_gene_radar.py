from math import pi

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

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

    def get_plot(self):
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

        self.ax.set_title(self.gene)

        self.ax.set_facecolor(self.background_cmap(self.background_norm(self.target_results_max.max())))

        return artists

    def show(self):
        self.get_plot()
        plt.legend()
        plt.show()
