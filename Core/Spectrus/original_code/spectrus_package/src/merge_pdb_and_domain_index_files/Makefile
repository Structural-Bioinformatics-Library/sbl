all:	io.c main.c messages.lib my_memory.lib
	$(CC) -Wno-write-strings -O3 main.c -o merge_PDB_and_domain_index_files -lm

clean:
	rm -f merge_PDB_and_domain_index_files