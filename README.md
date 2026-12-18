# KMAT

### Singularity

KMC requires an old version of Python, so for most modern machines compiling from source on the host OS will fail. It is **strongly recommended** you run KMAT through a Singularity container.

```bash
git clone --recursive https://github.com/martinjvickers/kmer_search
cd kmer_search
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

### Building a Kmer Matrix

Create kmer database for all your accessions.

```bash
kmc -fm -k3 -ci3 my_accession.fa my_accession /tmp/
```

Create a file that contains the names of all your accessions (matching the names of the kmer databases) on seperate lines, which will from now be referred to as `accessions.txt`:

```
accession1
accession2
accession3
```

Create a union 'master' database from all these invidual databases. Create a file `union_input.txt` like so:

```
INPUT:
s1=database1
s2=database2
s3=database3

OUTPUT:
master=s1 + s2 + s3```

Then run the following command:

```bash
kmc_tools complex union_input.xt
```

Create a blank matrix file, ready for population

```bash
kmat-build -m master -k accessions.txt -o matrix -pa
```

Then for each accession, run this command where $ACCESSION_INDEX is the 0-based index of the accession in `accessions.txt`:

```bash
kmat-build -m master -k accessions.txt -n $ACCESSION_INDEX -o matrix
```