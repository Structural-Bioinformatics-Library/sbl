doc:
	doxygen MyDoxyfile;

forms:

	rm -rf html/form_*.png;  doxygen MyDoxyfile;

clean: 
	rm -rf html latex;

jpg:
	echo 'rm -rf FIG/*jpg; for x in FIG/*pdf; convert -antialias $$x $$x.jpg;'
