doc:
	doxygen MainDoxyfile;

forms:

	rm -rf html/form_*.png;  doxygen MainDoxyfile;

clean: 
	rm -rf html;

jpg:
	echo 'rm -rf fig/*jpg; for x in fig/*pdf; convert -antialias $$x $$x.jpg;'
