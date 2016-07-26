---
#
# Use the widgets beneath and the content will be
# inserted automagically in the webpage. To make
# this work, you have to use › layout: frontpage
#
title: 
layout: page
plugins:
  - platform:
    title: For MacOS and Linux 64 bits
    source: /applications/sbl-plugins-installer-unix.py
mosaic:
  - group:
    - name: "Space Filling Models"
    - row:
      - image:
          source: /images/space-filling-models/Space_filling_model_interface_finder_logo.png
          url: "http://sbl.inria.fr/doc/Space_filling_model_interface_finder-user-manual.html"
          caption: Finding interfaces
          binlinux: /archives/applications/sbl-bif-linux-64.tgz
          binmacos: /archives/applications/sbl-bif-macos.tgz
      - image:
          source: /images/space-filling-models/Space_filling_model_coarse_graining_logo.png
          url: "http://sbl.inria.fr/doc/Space_filling_model_coarse_graining-user-manual.html"
          caption: Designing coarse grain models
          binlinux: /archives/applications/sbl-ballcovor-linux-64.tgz
          binmacos: /archives/applications/sbl-ballcovor-macos.tgz
      - image:
          source: /images/space-filling-models/Space_filling_model_shelling_diagram_surface_encoding_logo.png
          url: "http://sbl.inria.fr/doc/Space_filling_model_shelling_diagram_surface_encoding-user-manual.html"
          caption: "Shelling diagrams: encoding"
          binlinux: /archives/applications/sbl-vorshell-bp-linux-64.tgz
          binmacos: /archives/applications/sbl-vorshell-bp-macos.tgz
    - row:
      - image:
          source: /images/space-filling-models/Space_filling_model_interface_logo.png
          url: "http://sbl.inria.fr/doc/Space_filling_model_interface-user-manual.html"
          caption: Dissecting interfaces
          binlinux: /archives/applications/sbl-intervor-linux-64.tgz
          binmacos: /archives/applications/sbl-intervor-macos.tgz
      - image:
          source: /images/space-filling-models/Space_filling_model_surface_volume_logo.png
          url: "http://sbl.inria.fr/doc/Space_filling_model_surface_volume-user-manual.html"
          caption: Molecular surfaces, volumes and packing
          binlinux: /archives/applications/sbl-vorlume-linux-64.tgz
          binmacos: /archives/applications/sbl-vorlume-macos.tgz
      - image:
          source: /images/space-filling-models/Space_filling_model_shelling_diagram_comparison_logo.png
          url: "http://sbl.inria.fr/doc/Space_filling_model_shelling_diagram_comparison-user-manual.html"
          caption: "Shelling diagrams: comparison"
          binlinux: /archives/applications/sbl-compatch-linux-64.tgz
          binmacos: /archives/applications/sbl-compatch-macos.tgz
  - group:
    - name: "Conformational Analysis"
    - row:
      - image:
          source: /images/conformational-analysis/Landscape_explorer_logo.png
          url: "http://sbl.inria.fr/doc/Landscape_explorer-user-manual.html"
          caption: Landscape explorer
          binlinux: /archives/applications/sbl-landexp-linux-64.tgz  
          binmacos: /archives/applications/sbl-landexp-macos.tgz
      - image:
          source: /images/conformational-analysis/Conformational_ensemble_analysis_logo.png
          url: "http://sbl.inria.fr/doc/Conformational_ensemble_analysis-user-manual.html"
          caption: Conformational ensemble analysis
          binlinux: /archives/applications/sbl-conf-ensemble-analysis-linux-64.tgz  
          binmacos: /archives/applications/sbl-conf-ensemble-analysis-macos.tgz
      - image:
          source: /images/conformational-analysis/Conformational_ensemble_comparison_logo.png
          url: "http://sbl.inria.fr/doc/Conformational_ensemble_comparison-user-manual.html"
          caption: Conformational ensembles comparison
          binlinux: /archives/applications/sbl-conf-ensemble-comparison-linux-64.tgz
          binmacos: /archives/applications/sbl-conf-ensemble-comparison-macos.tgz
    - row:
      - image:
          source: /images/conformational-analysis/Transition_graph_of_energy_landscape_builders_logo.png
          url: "http://sbl.inria.fr/doc/Transition_graph_of_energy_landscape_builders-user-manual.html"
          caption: Transition graphs
          binlinux: /archives/applications/sbl-tg-builder-linux-64.tgz
          binmacos: /archives/applications/sbl-tg-builder-macos.tgz
      - image:
          source: /images/conformational-analysis/Energy_landscape_analysis_logo.png
          url: "http://sbl.inria.fr/doc/Energy_landscape_analysis-user-manual.html"
          caption: Energy landscape analysis
          binlinux: /archives/applications/sbl-energy-landscape-analysis-linux-64.tgz
          binmacos: /archives/applications/sbl-energy-landscape-analysis-macos.tgz
      - image:
          source: /images/conformational-analysis/Energy_landscape_comparison_logo.png
          url: "http://sbl.inria.fr/doc/Energy_landscape_comparison-user-manual.html"
          caption: Energy landscapes comparison
          binlinux: /archives/applications/sbl-energy-landscape-comparison-linux-64.tgz
          binmacos: /archives/applications/sbl-energy-landscape-comparison-macos.tgz
  - group:
    - name: "Large Assemblies"
    - row:
      - image:
          source: /images/large-assemblies/Connectivity_inference_logo.png
          url: "http://sbl.inria.fr/doc/Connectivity_inference-user-manual.html"
          caption: Connectivity inference 
          python: true 
  - group:
    - name: "Integrated Analysis"
    - row:
      - image:
          source: /images/integrated-analysis/Binding_affinity_prediction_logo.png
          url: "http://sbl.inria.fr/doc/Binding_affinity_prediction-user-manual.html"
          caption: Binding affinity prediction 
          python: true 
  - group:
    - name: "Data Management"
    - row:
      - image:
          source: /images/data-management/PALSE_logo.png
          url: "http://sbl.inria.fr/doc/PALSE-user-manual.html"
          caption: XML data parsing and analysis
          python: true
      - image:
          source: /images/data-management/Batch_manager_logo.png
          url: "http://sbl.inria.fr/doc/Batch_manager-user-manual.html"
          caption: Managing multiple runs
          python: true
  - group:
    - name: "Data Analysis"
    - row:
      - image:
          source: /images/data-analysis/Density_difference_based_clustering_logo.png
          url: "http://sbl.inria.fr/doc/Density_difference_based_clustering-user-manual.html"
          caption: Density difference based clustering
          python: true
---

<div class="row t60">
{% if page.plugins%}

<i><center><h1>Applications:</h1></center></i>

At the end-user level, the <b>SBL</b> provides binary programs that
can be run from the command-line. To ease the process of using them,
the SBL also provides plugins for the most popular molecular
visualization tools: <a
href="http://www.ks.uiuc.edu/Research/vmd/">Visual Molecular Dynamics
(VMD)</a> and <a href="http://www.pymol.org/">PyMOL</a>. See the <a
href="http://sbl.inria.fr/doc/">documentation</a> for more details.

<i><center><h2>Platform specific auto-install scripts</h2></center></i>

<center>
<table>
{% for platforms in page.plugins %}
<tr>
<td>
<center><a href= "{{ platforms.source }}">
{{platforms.title}}
</a></center>
</td>
</tr>
{% endfor %}
</table>
</center>

{% endif %}


{% if page.mosaic %}
<i><center><h2>Direct Access</h2></center></i>
{% for groups in page.mosaic %}

{% for names in groups.group %}
{% if names.name %}
<br/><h2>{{names.name}}</h2>
{% endif %}
{% endfor %}

<center>
<table>
{% for rows in groups.group %}
<tr>
{% for images in rows.row %}
<td>
<center><a href="{{ images.image.url }}">
<img src="{{ images.image.source }}" width="200" height="200">
</a></center>
</td>
{% endfor %}
</tr>
<tr>
{% for images in rows.row %}
<td class="caption">
<center><a href="{{ images.image.url }}">
<font size="4">{{ images.image.caption }}</font>
</a></center>
{% if images.image.binlinux %}
</br>
<center><a href="{{ images.image.binlinux }}" onclick="var that=this;ga('send', 'event', 'application', 'download', '{{ images.image.binlinux }}');setTimeout(function(){location.href=that.href;},200);return false;">
<img src="/images/Linux-logo.png" width="47" height="50"/>
</a>
<a href="{{ images.image.binmacos }}" onclick="var that=this;ga('send', 'event', 'application', 'download', '{{ images.image.binmacos }}');setTimeout(function(){location.href=that.href;},200);return false;">
<img src="/images/Apple-logo-rainbow.png" width="50" height="50"/>
</a></center>
{% endif %}
{% if images.image.python %}
</br>
<center><img src="/images/Python-logo.png" width="50" height="50"/></center>
{% endif %}
</td>
{% endfor %}
</tr>  
{% endfor %}
</table>
</center>

{% endfor %}
{% endif %}
</div><!-- /.row -->