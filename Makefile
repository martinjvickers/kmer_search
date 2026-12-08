CC = g++ -O3 -std=c++14 -DSEQAN_HAS_ZLIB -DNDEBUG -DSEQAN_DISABLE_VERSION_CHECK -DSEQAN_ENABLE_TESTING=0 -DSEQAN_ENABLE_DEBUG=0 -static -static-libgcc -static-libstdc++
LIB = -Wl,--whole-archive -lpthread -lgmp -lgmpxx -lz -lm -llzma -lbz2 -lrt -Wl,--no-whole-archive
INC = -I. -I./seqan/include -I/usr/include/eigen3
LD =  KMC/bin/libkmc_core.a 

all : KMC/bin/libkmc_core.a kmer_search kmer_pa_matrix kmat-build kmer_pa_matrix_search kmer_pa_matrix_gene_search kmer_pa_matrix_dump kmer_pa_matrix_gene_search_multi kmer_pa_matrix_pa_pheno_score kmat-random-sample kmat-gwas kmer_pa_matrix_pa_pheno_grammar_score kmat-query-fasta

kmer_search : other/kmer_search.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix : other/kmer_pa_matrix.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmat-build : kmat_build.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_search : other/kmer_pa_matrix_search.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_gene_search : other/kmer_pa_matrix_gene_search.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_dump : other/kmer_pa_matrix_dump.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_gene_search_multi : other/kmer_pa_matrix_gene_search_multi.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_pa_pheno_score : other/kmer_pa_matrix_pa_pheno_score.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmat-random-sample : kmat_random_sample.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmat-gwas : kmat_gwas.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
kmer_pa_matrix_pa_pheno_grammar_score : other/kmer_pa_matrix_pa_pheno_grammar_score.cpp
		$(CC) -O3 $^ $(INC) $(LIB) -o $@
kmat-query-fasta : kmat_query_fasta.cpp
		$(CC) -O3 $^ $(LD) $(INC) $(LIB) -o $@
clean:
		rm kmer_search kmer_pa_matrix kmat-build kmer_pa_matrix_search kmer_pa_matrix_gene_search kmer_pa_matrix_dump kmer_pa_matrix_gene_search_multi kmer_pa_matrix_pa_pheno_score kmat-gwas kmer_pa_matrix_pa_pheno_grammar_score kmat-query-fasta kmat-random-sample
