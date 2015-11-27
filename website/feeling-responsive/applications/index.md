---
#
# Use the widgets beneath and the content will be
# inserted automagically in the webpage. To make
# this work, you have to use › layout: frontpage
#
layout: page
plugins:
  - platform:
    title: For Linux 64 bits
    source: /applications/sbl-plugins-installer-linux.sh
  - platform:
    title: For MacOS
    source: /applications/sbl-plugins-installer-macos.sh
mosaic:
  - group:
    - name: "Space Filling Models"
    - row:
      - image:
          source: /images/space-filling-models/Space_filling_model_interface_finder_logo.png
          url: http://sbl.inria.fr/doc/Space_filling_model_interface_finder-user-manual.html
          caption: Finding interfaces
          bins:
            - bin: sbl-bif-linux-64.tgz
	    - bin: sbl-bif-macos.tgz
      - image:
          source: /images/space-filling-models/Space_filling_model_coarse_graining_logo.png
          url: http://sbl.inria.fr/doc/Space_filling_model_coarse_graining-user-manual.html
          caption: Designing coarse grain models
	  bins:
            - bin: sbl-ballcovor-linux-64.tgz
	    - bin: sbl-ballcovor-macos.tgz
      - image:
          source: /images/space-filling-models/Space_filling_model_shelling_diagram_surface_encoding_logo.png
          url: http://sbl.inria.fr/doc/Space_filling_model_shelling_diagram_surface_encoding-user-manual.html
          caption: "Shelling diagrams: encoding"
	  bins:
	    - bin: sbl-vorshell-linux-64.tgz
	    - bin: sbl-vorshell-macos.tgz
    - row:
      - image:
          source: /images/space-filling-models/Space_filling_model_interface_logo.png
          url: http://sbl.inria.fr/doc/Space_filling_model_interface-user-manual.html
          caption: Dissecting interfaces
	  bins:
	    - bin: sbl-intervor-linux-64.tgz
	    - bin: sbk-intervor-macos.tgz
      - image:
          source: /images/space-filling-models/Space_filling_model_surface_volume_logo.png
          url: http://sbl.inria.fr/doc/Space_filling_model_surface_volume-user-manual.html
          caption: Molecular surfaces, volumes and packing
	  bins:
            - bin: sbl-vorlume-linux-64.tgz
	    - bin: sbl-vorlume-macos.tgz
      - image:
          source: /images/space-filling-models/Space_filling_model_shelling_diagram_comparison_logo.png
          url: http://sbl.inria.fr/doc/Space_filling_model_shelling_diagram_comparison-user-manual.html
          caption: "Shelling diagrams: comparison"
	  bins:
            - bin: sbl-compatch-linux-64.tgz
	    - bin: sbl-compatch-macos.tgz
  - group:
    - name: "Conformational Analysis"
    - row:
      - image:
          source: /images/conformational-analysis/Conformational_ensemble_analysis_logo.png
          url: http://sbl.inria.fr/doc/Conformational_ensemble_analysis-user-manual.html
          caption: Conformational ensemble analysis
          bins:
            - bin: sbl-conf-ensemble-analysis-linux-64.tgz  
      - image:
          source: /images/conformational-analysis/Conformational_ensemble_comparison_logo.png
          url: http://sbl.inria.fr/doc/Conformational_ensemble_comparison-user-manual.html
          caption: Conformational ensembles comparison
	  bins:
	    - bin: sbl-conf-ensemble-comparison-linux-64.tgz
      - image:
          source: /images/conformational-analysis/Transition_graph_of_energy_landscape_builders_logo.png
          url: http://sbl.inria.fr/doc/Transition_graph_of_energy_landscape_builders-user-manual.html
          caption: Transition graphs
	  bins:
            - bin: sbl-tg-builder-linux-64.tgz 
    - row:
      - image:
          source: /images/conformational-analysis/Energy_landscape_analysis_logo.png
          url: http://sbl.inria.fr/doc/Energy_landscape_analysis-user-manual.html
          caption: Energy landscape analysis
	  bins:
            - bin: sbl-energy-landscape-analysis-linux-64.tgz 
      - image:
          source: /images/conformational-analysis/Energy_landscape_comparison_logo.png
          url: http://sbl.inria.fr/doc/Energy_landscape_comparison-user-manual.html
          caption: Energy landscapes comparison
          bins:
            - bin: sbl-energy-landscape-comparison-linux-64.tgz 
  - group:
    - name: "Large Assemblies"
    - row:
      - image:
          source: /images/large-assemblies/Connectivity_inference_logo.png
          url: http://sbl.inria.fr/doc/Connectivity_inference-user-manual.html
          caption: Connectivity inference  
  - group:
    - name: "Data Management"
    - row:
      - image:
          source: /images/data-management/PALSE_logo.png
          url: http://sbl.inria.fr/doc/PALSE-user-manual.html
          caption: XML data parsing and analysis
      - image:
          source: /images/data-management/Batch_manager_logo.png
          url: http://sbl.inria.fr/doc/Batch_manager-user-manual.html
          caption: Managing multiple runs
  - group:
    - name: "Data Analysis"
    - row:
      - image:
          source: /images/data-analysis/Density_difference_based_clustering_logo.png
          url: http://sbl.inria.fr/doc/Density_difference_based_clustering-user-manual.html
          caption: Density difference based clustering
---
