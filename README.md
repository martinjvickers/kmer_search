# KMAT

### Singularity

KMC requires an old version of Python, so for most modern machines compiling from source on the host OS will fail. It is **strongly recommended** you run KMAT through a Singularity container.

```bash
singularity build kmat.sif singularity.def 
```

### Compiling

You can still try to compile kmer_search on your machine like so, but may fail if you do not have Python 3.10:

```
git clone --recursive https://github.com/martinjvickers/kmer_search
cd kmer_search
git submodule update --init --recursive
make -C KMC
make
```

### Running

kmat-build --help
kmat-query-fasta --help
kmat-gwas --help
kmat-random-sample --help