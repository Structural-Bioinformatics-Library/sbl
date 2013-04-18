doc:
	doxygen MainDoxyfile;

forms:

	rm -rf html/form_*.png;  doxygen MainDoxyfile;

clean: 
	rm -rf html;

jpg:
	echo 'rm -rf FIG/*jpg; for x in FIG/*pdf; convert -antialias $$x $$x.jpg;'
