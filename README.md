# kmer_search

### List files

Matrix, accession and k-mer database lists contain one entry per line.
Blank and whitespace-only lines are ignored, as are lines whose first
non-whitespace character is `#`. The first whitespace-separated field is
the filename or accession; any trailing text is ignored. Spaces and tabs
therefore cannot be part of an entry. Both LF and CRLF line endings work.
Entry order and duplicates are preserved, so accession positions still
correspond to the matrix bits.

### Tests

Run `make test` with Python 3 and a C++14 compiler installed. Tests compile
all ten production list-reader wrappers and the shared parser in isolation;
KMC and SeqAn submodules are not required. The harness substitutes
`std::string` for SeqAn's `CharString`, so this is not a full application
build or an end-to-end matrix search.

### Compiling

Getting this to compile on my machine;

```
git submodule update --init --recursive
cd KMC
make -j8
cd ../
make
```

### Running

```
./kmer_search -f examples/test_dna.fq -k examples/3mer
```




```
singularity exec ~/oldscratch/bin/kmer_pa.img kmer_pa_matrix_new -k meh.txt -m master_kmers > result.txt
singularity exec ~/oldscratch/bin/kmer_pa.img kmer_pa_matrix_new -k meh.txt -m master_kmers > result.txt
```



```
kmer_pa_matrix_new -k examples/massive_list.txt -m examples/3mers -o meh.out --create-pa
kmer_pa_matrix_new -k examples/massive_list.txt -m examples/3mers -o meh.out -n NUMBER_OF_RECORD
```

