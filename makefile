#CC = g++ -O3 -march=native -std=c++14 -mavx2 -DSEQAN_HAS_ZLIB -DNDEBUG -DSEQAN_DISABLE_VERSION_CHECK -DSEQAN_ENABLE_TESTING=0 -DSEQAN_ENABLE_DEBUG=0 -static -static-libgcc -static-libstdc++
#CC = g++ -O3 -march=native -std=c++14 -DSEQAN_HAS_ZLIB -DNDEBUG -DSEQAN_DISABLE_VERSION_CHECK -DSEQAN_ENABLE_TESTING=0 -DSEQAN_ENABLE_DEBUG=0 -static -static-libgcc -static-libstdc++
CC = g++ -O3 -std=c++14 -DSEQAN_HAS_ZLIB -DNDEBUG -DSEQAN_DISABLE_VERSION_CHECK -DSEQAN_ENABLE_TESTING=0 -DSEQAN_ENABLE_DEBUG=0 -static -static-libgcc -static-libstdc++
LIB = -Wl,--whole-archive -lpthread -lgmp -lgmpxx -lz -lm -llzma -lbz2 -lrt -Wl,--no-whole-archive
INC = -I./seqan/include -I/usr/include/eigen3
LD =  KMC/bin/libkmc_core.a 

.DEFAULT_GOAL := all

.PHONY: test
test:
		python3 -m unittest discover -s tests -v

# Rebuild list consumers when the shared parser changes. Existing compile
# recipes use $^, so filter headers out of the compiler input below.
LIST_CONSUMERS = kmer_pa_matrix_new kmer_pa_matrix_search kmer_pa_matrix_gene_search kmer_pa_matrix_dump kmer_pa_matrix_gene_search_multi kmer_pa_matrix_pa_pheno_score kmer_pa_matrix_pa_pheno_random kmer_pa_matrix_pa_pheno_score_faster kmer_pa_matrix_pa_pheno_grammar_score kmat_gene_search
$(LIST_CONSUMERS): list_file.h

all : KMC/bin/libkmc_core.a kmer_search kmer_pa_matrix kmer_pa_matrix_new kmer_pa_matrix_search kmer_pa_matrix_gene_search kmer_pa_matrix_dump kmer_pa_matrix_gene_search_multi kmer_pa_matrix_pa_pheno_score kmer_pa_matrix_pa_pheno_random kmer_pa_matrix_pa_pheno_score_faster kmer_pa_matrix_pa_pheno_grammar_score kmat_gene_search

kmer_search : kmer_search.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix : kmer_pa_matrix.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
#kmer_msearch : kmer_msearch.cpp MurmurHash3.h  MurmurHash3.cpp
#		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_new : kmer_pa_matrix_new.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_search : kmer_pa_matrix_search.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_gene_search : kmer_pa_matrix_gene_search.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_dump : kmer_pa_matrix_dump.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_gene_search_multi : kmer_pa_matrix_gene_search_multi.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_pa_pheno_score : kmer_pa_matrix_pa_pheno_score.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_pa_pheno_random : kmer_pa_matrix_pa_pheno_random.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_pa_pheno_score_faster : kmer_pa_matrix_pa_pheno_score_faster.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_pa_pheno_grammar_score : kmer_pa_matrix_pa_pheno_grammar_score.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(INC) $(LIB) -o $@
kmat_gene_search : kmat_gene_search.cpp
		$(CC) -O3 $(filter %.cpp,$^) $(LD) $(INC) $(LIB) -o $@
clean:
		rm kmer_search kmer_msearch kmer_pa_matrix kmer_pa_matrix_new kmer_pa_matrix_search kmer_pa_matrix_gene_search kmer_pa_matrix_dump kmer_pa_matrix_gene_search_multi kmer_pa_matrix_pa_pheno_score kmer_pa_matrix_pa_pheno_score_faster kmer_pa_matrix_pa_pheno_grammar_score kmat_gene_search

