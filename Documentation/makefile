doc:
	doxygen Doxyfile;

forms:

	rm -rf html/form_*.png;  doxygen Doxyfile;

clean: 
	rm -rf html;

jpg:
	echo 'rm -rf fig/*jpg; for x in fig/*pdf; convert -antialias $$x $$x.jpg;'
