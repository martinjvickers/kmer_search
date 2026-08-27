/*
 *  kmer_search
 *  Written by Martin Vickers @ John Innes Centre
 *  martin.vickers @ jic dot ac dot uk
 *
 * */

#include <iostream>
#include <stdlib.h>
#include <stdio.h>
#include <seqan/arg_parse.h>
#include "KMC/include/kmc_runner.h"
#include "KMC/kmc_api/kmc_file.h"
#include <chrono>
#include <boost/dynamic_bitset.hpp>
#include <fstream>
#include <unistd.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <string>
#include <set>
#include <queue>
#include <algorithm>
#include <limits>
#include <seqan/seq_io.h>
#include <Eigen/Dense>  // Main Eigen header
#include <boost/math/distributions/students_t.hpp> // For p-value computation
#include <boost/math/distributions/fisher_f.hpp>

using namespace seqan2;
using namespace std;
using namespace std::chrono;

struct ModifyStringOptions 
{
	CharString kmerDatabasesFilenames;
	CharString phenotypeFilename;
	int kmer_size;
	CharString outputFilename;
	bool createPAfile;
	CharString geneFilename;
	CharString popFilename;
	int threads = 1;
	int blocks = 1;
	bool displayPA = false;
	int top_n = 1000000;
	bool print_all = false;
	int n_pcs = 2;
};

ModifyStringOptions options; // global

struct kmer
{
	uint64 k;
	vector<uint64> bits;
};

/*
 * Inputs:
 * 	list of accessions 	= unified_list.txt
 * 	kmer size		= 31
 * 	phenotype list		= watkins_wheatblast_phenotypes.txt
 *	list of PA matrix files = matrix_list.txt
 *	population scores	= 
 *
 * */
seqan2::ArgumentParser::ParseResult parseCommandLine(ModifyStringOptions & options, 
                                                    int argc, char const ** argv) {
  ArgumentParser parser("kmer_pa_matrix");
  addOption(parser, ArgParseOption("k", "kmer-databases",
			           "A file with a list of kmer databases",
                                    ArgParseArgument::STRING, "TEXT", true));
  setRequired(parser, "kmer-databases");

  addOption(parser, ArgParseOption("p", "phenotype-file",
			           "Your phenotype file for each accession. Accession names must match the accession files exactly.",
                                   ArgParseArgument::STRING, "TEXT", true));

  addOption(parser, ArgParseOption("s", "kmer-size",
	                           "At the moment we specify the kmer size, this should match the kmer size of the database",
	                            ArgParseArgument::INTEGER, "INT"));
  setRequired(parser, "kmer-size");

  addOption(parser, ArgParseOption("i", "input-matrix-file",
			           "This is the PA matrix file",
				   ArgParseArgument::STRING, "TEXT", true));
  setRequired(parser, "input-matrix-file");

  addOption(parser, ArgParseOption("pop", "population-structure-file",
                                     "This is the population structure file",
                                        ArgParseArgument::STRING, "TEXT", true));
  setRequired(parser, "population-structure-file");

  addOption(parser, ArgParseOption("t", "threads",
			           "Number of threads to use. Ideally the same as the number of cpu-cores you have available to you.",
				   ArgParseArgument::INTEGER, "INT"));

  addOption(parser, ArgParseOption("b", "blocks",
			           "Number of blocks of 8MB to read into memory for each PA matrix you have",
				   ArgParseArgument::INTEGER, "INT"));

  addOption(parser, ArgParseOption("N", "top-n",
                                   "Keep at most this may k-mers with the smallest min p-value",
                                   ArgParseArgument::INTEGER, "INT"));

  addOption(parser, ArgParseOption("a", "print-all",
			  	   "Print every passing kmer"));

  addOption(parser, ArgParseOption("npc", "n-pcs",
                                   "Number of population-structure principal components to use as covariates (default 2)",
                                   ArgParseArgument::INTEGER, "INT"));

  addOption(parser, seqan2::ArgParseOption("d", "display", "Display Presence/Absence matrix."));

  setShortDescription(parser, "kmat-gwas -s 31 -t 64 -b 100 -k unified_list.txt -p matrix_list.txt -pop PCA_full.tsv");
  setVersion(parser, "0.0.1");
  setDate(parser, "March 2026");
  addUsageLine(parser, "-k kmerdb -i pa_matrix.bin \
                        [\\fIOPTIONS\\fP] ");
  addDescription(parser, "");
  ArgumentParser::ParseResult res = parse(parser, argc, argv);

  if (res != ArgumentParser::PARSE_OK){
    return res;
  }

  getOptionValue(options.kmerDatabasesFilenames, parser, "kmer-databases");
  getOptionValue(options.phenotypeFilename, parser, "phenotype-file");
  getOptionValue(options.outputFilename, parser, "input-matrix-file");
  getOptionValue(options.kmer_size, parser, "kmer-size");
  getOptionValue(options.threads, parser, "threads");
  getOptionValue(options.blocks, parser, "blocks");
  getOptionValue(options.popFilename, parser, "population-structure-file");
  options.displayPA = isSet(parser, "display");

  options.print_all = isSet(parser, "print-all");
  if(isSet(parser, "top-n"))
  {
  	getOptionValue(options.top_n, parser, "top-n");
	if(options.top_n < 1)
	{
		cerr << "Error: --top-n must be at least 1." << endl;
		return ArgumentParser::PARSE_ERROR;
	}
  }
  if(isSet(parser, "n-pcs"))
  {
  	getOptionValue(options.n_pcs, parser, "n-pcs");
	if(options.n_pcs < 1)
	{
		cerr << "Error: --n-pcs must be at least 1." << endl;
		return ArgumentParser::PARSE_ERROR;
	}
  }

  return ArgumentParser::PARSE_OK;
}

int encode(const std::string& kmer, unsigned long long int& x_ull) 
{
	x_ull = 0;
	for (size_t i = 0; i < kmer.length(); ++i) 
	{
		char nucleotide = kmer[i];
		switch (nucleotide) 
		{
			case 'A':
				// No need to change bits, as both bits are 0 by default in an unsigned long long int
				break;
			case 'G':
				x_ull |= (1ULL << (2*i + 1));
				break;
			case 'C':
				x_ull |= (1ULL << (2*i));
				break;
			case 'T':
				x_ull |= (1ULL << (2*i));
				x_ull |= (1ULL << (2*i + 1));
				break;
			default:
				return 1; // Return an error code if an invalid character is encountered
		}
	}
	return 0;
}

int decode(const unsigned long long int& x_ull, std::string& kmer, uint32 kmer_length) 
{
	kmer.clear();
	for (size_t i = 0; i < kmer_length; ++i)
	{
		unsigned long long int mask = 3ULL << (2*i);
		unsigned long long int nucleotide_bits = (x_ull & mask) >> (2*i);
		switch (nucleotide_bits)
		{
			case 0:
				kmer += 'A';
				break;
			case 1:
				kmer += 'C';
				break;
			case 2:
				kmer += 'G';
				break;
			case 3:
				kmer += 'T';
				break;
			default:
				return 1; // Return an error code if unexpected bits are encountered
		}
	}
	return 0;
}

vector<CharString> createFileList(CharString kmerDatabaseList)
{
	vector<CharString> v;
	string line;
	ifstream file(toCString(kmerDatabaseList));
	if (file.is_open())
	{
		while (getline(file, line)) 
		{
			v.push_back(line);
		}
		file.close();
	}
	return v;
}

int readPhenotypeList(CharString phenotypesFilename,
		      map<CharString, vector<double>> &v,
		      vector<CharString> &phenotypeNames)
{
	string line;
	ifstream file(toCString(phenotypesFilename));
	if (file.is_open())
	{
		int count = 0;
		while (getline(file, line))
		{
			//cout << line << endl;
			std::vector<std::string> tokens;
			std::istringstream iss(line);
			std::string token;
			while(std::getline(iss, token, '\t'))
			{
				tokens.push_back(token);
			}

			// list of phenotype names
			if(count == 0)
			{
				for(int i = 1; i < tokens.size(); i++)
				{
					phenotypeNames.push_back(tokens[i]);
				}
			}
			else // the phenotype scores for each accession
			{	
				vector<double> scores;
				for(int i = 1; i < tokens.size(); i++)
				{
					scores.push_back(stod(tokens[i]));
				}
				v.insert({tokens[0], scores});
			}
			count++;
		}
		file.close();

	}
	return 0;
}

void createKmerFileList(CharString kmers_to_search_for, std::set<uint64> &v)
{
	string line;
	ifstream file(toCString(kmers_to_search_for));
	if (file.is_open())
	{
		while (getline(file, line))
		{
			unsigned long long int encoded;
	                encode(line, encoded);
			v.insert(encoded);
		}
		file.close();
	}
}

uint64_t reverseBits(uint64_t n)
{
	bitset<64> bits(n);
	string s = bits.to_string();
	reverse(s.begin(), s.end());
	return bitset<64>(s).to_ulong();
}

int openAllFiles(vector<ifstream> &fileStreams, int numFiles, vector<CharString> &filenames)
{
	// Open all files
	for (int i = 0; i < numFiles; i++)
	{
		fileStreams[i].open(toCString(filenames[i]), std::ios::binary);
		if (!fileStreams[i])
		{
			cerr << "Error opening file: " << filenames[i] << std::endl;
			return 1; 
		}
	}
	return 0;
	
}

int closeAllFiles(vector<ifstream> &fileStreams, int numFiles, vector<CharString> &filenames)
{
	// Open all file
	for (int i = 0; i < numFiles; i++)
	{
		fileStreams[i].close();
		cerr << "Closed\t" << filenames[i] << endl;
	}
	return 0;
}	

int readLineFromAllFilesBuf(vector<ifstream> &fileStreams, int numFiles, vector<kmer> &matrix_buf_vec, int mb, vector<uint64_t> &buffer)
{
	// 8MB buffer size
	const size_t buffer_size = 1 * 1024 * 1024;

	if(buffer.size() < buffer_size)
	{
		buffer.resize(buffer_size);
	}

	// work on one file
        for(int i = 0; i < numFiles; i++)
	{
		int kmer_counter = 0;

		// populate matrix_buf_vec with mb X buffersize of data
		for(int m = 0; m < mb; m++)
		{
			//vector<uint64_t> buffer(buffer_size);
		
			size_t read_count = fileStreams[i].read(reinterpret_cast<char*>(buffer.data()), buffer_size * sizeof(uint64_t)).gcount() / sizeof(uint64_t);
			if (read_count == 0) break;  // End of file

			// add everything to memory
			for(int j = 0; j < read_count; j+=2)
			{
				uint64_t k = buffer[j];
				uint64_t b = buffer[j+1];

				if(i == 0) // populate the matrix_buf_vec if not done before
				{
					kmer result;
					result.k = k;
					vector<uint64_t> vec(numFiles, 0);
					vec[i] = b;
					result.bits = vec;
				
					matrix_buf_vec.push_back(result);
				}
				else
				{
					matrix_buf_vec[kmer_counter].bits[i] = b;
				}

				kmer_counter++;
			}
		}
	}

        return 0;
}

struct ThreadResult
{
	kmer k_value;
	vector<double> vec;
	int num_bits_set;
	vector<long double> pvals;
};

static long double minPhenotypeP(const ThreadResult &r)
{
	if(r.pvals.empty())
	{
		return numeric_limits<long double>::infinity();
	}
	long double m = r.pvals[0];
	for(size_t i = 1; i < r.pvals.size(); ++i)
	{
		if(r.pvals[i] < m)
		{
			m = r.pvals[i];
		}
	}
	return m;
}

struct HitRow
{
	long double min_p;
	ThreadResult row;
};

static void keepSmallestByMinP(vector<HitRow> &v, int n)
{
	if(n < 1 || static_cast<int>(v.size()) <= n)
	{
		return;
	}
	nth_element(v.begin(), v.begin() + n, v.end(), [](const HitRow &a, const HitRow &b) {return a.min_p < b.min_p; });
	v.resize(static_cast<size_t>(n));
}

struct ThreadData
{
	vector<kmer> *matrix_buf;
	vector<CharString> *accessionNamesInPA;
	map<CharString, vector<double>> *phenotypes;
	map<CharString, vector<double>> *population_scores;
	vector<int> *pheno_to_accession_map;
	int num_phenoms;
	size_t start_idx, end_idx;
	vector<ThreadResult> *results; // Store results
	pthread_mutex_t *mutex; // Synchronization
};

/* ========================== UPDATED process_chunk ========================== */
/* Minimal-change FWL/QR version: no changes to ThreadData or call sites */
void *process_chunk(void *arg)
{
	ThreadData *data = static_cast<ThreadData *>(arg);
	vector<kmer> &matrix_buf = *data->matrix_buf;
	vector<CharString> &accessionNamesInPA = *data->accessionNamesInPA;
	map<CharString, vector<double>> &phenotypes = *data->phenotypes;
	map<CharString, vector<double>> &population_scores = *data->population_scores;
	vector<int> &pheno_to_accession_map = *data->pheno_to_accession_map;
	const int P = data->num_phenoms;
	const int N = static_cast<int>(pheno_to_accession_map.size());
	const int n_pcs = options.n_pcs;
	const int K = 1 + n_pcs; // intercept + PCs

	// --- Build dense Y (N x P) and C (N x K) once per thread in the row order of pheno_to_accession_map
	Eigen::MatrixXd Y(N, P);
	Eigen::MatrixXd C(N, K);
	std::vector<int>      word_idx(N);
	std::vector<uint64_t> bit_mask(N);

	for (int r = 0; r < N; ++r) {
		const int i = pheno_to_accession_map[r];
		CharString &acc = accessionNamesInPA[i];

		auto &ph = phenotypes[acc]; // assume present
		for (int v = 0; v < P; ++v) Y(r, v) = ph[v];

		auto &pcs = population_scores[acc];
		if (static_cast<int>(pcs.size()) < n_pcs) {
			cerr << "Error: accession " << acc << " has " << pcs.size()
			     << " population-structure component(s), but --n-pcs is " << n_pcs << "." << endl;
			exit(1);
		}
		C(r, 0) = 1.0;
		for (int c = 0; c < n_pcs; ++c) {
			C(r, 1 + c) = pcs[c];
		}

		word_idx[r] = i >> 6;
		bit_mask[r] = (1ULL << (i & 63));
	}

	// --- Thin-Q for C and residualize phenotypes once (FWL)
	Eigen::HouseholderQR<Eigen::MatrixXd> qr(C);
	Eigen::MatrixXd Q = qr.householderQ() * Eigen::MatrixXd::Identity(N, K); // (N x K)
	Eigen::MatrixXd Y_res = Y - Q * (Q.transpose() * Y);                      // (N x P)
	Eigen::RowVectorXd Syy_res = Y_res.colwise().squaredNorm();
	const int df = N - K - 1; // intercept + PCs + k-mer

	// --- Per-thread temporaries
	Eigen::VectorXd z(N);
	Eigen::VectorXd z_res(N);
	Eigen::VectorXd vec_eig(P);
	Eigen::RowVectorXd g(P);
	Eigen::VectorXd z_proj(K);

	vector<ThreadResult> local_results; // Store local results
	local_results.reserve(data->end_idx - data->start_idx);

	// for each kmer in the buffer
	for (size_t idx = data->start_idx; idx < data->end_idx; ++idx) 
	{
		auto &k = matrix_buf[idx];

		// Build z and count bits_set
		int num_bits_set = 0;
		for (int r = 0; r < N; ++r) {
			const bool present = (k.bits[word_idx[r]] & bit_mask[r]) != 0ULL;
			z[r] = present ? 1.0 : 0.0;
			num_bits_set += present;
		}
		if (num_bits_set == 0) continue;

		// Gate: vec = Y^T z (sum of phenotype values for carriers)
		vec_eig.noalias() = Y.transpose() * z;
		//bool pass_gate = false;
		//for (int v = 0; v < P; ++v) {
		//	if (vec_eig[v] > val_global) { pass_gate = true; break; }
		//}
		//if (!pass_gate) continue;

		// Residualize z w.r.t. [1, PC1, ..., PCn]
		z_proj.noalias() = Q.transpose() * z; // (K)
		z_res.noalias()  = z - Q * z_proj;    // (N)
		const double szz = z_res.squaredNorm();
		if (szz == 0.0) continue;

		// Vectorized association across all phenotypes at once
		g.noalias() = z_res.transpose() * Y_res; // (1 x P)

		const Eigen::RowVectorXd beta   = g.array() / szz;
		const Eigen::RowVectorXd RSS    = Syy_res.array() - beta.array() * g.array();
		const Eigen::RowVectorXd sigma2 = RSS.array() / static_cast<double>(df);
		const Eigen::RowVectorXd se     = (sigma2.array() / szz).sqrt();
		const Eigen::RowVectorXd trow   = beta.array() / se.array();

		vector<long double> pvals;
		pvals.reserve(P);
		boost::math::students_t_distribution<long double> t_dist(static_cast<long double>(df));
		for (int v = 0; v < P; ++v) {
			const long double tv = std::abs(static_cast<long double>(trow[v]));
			const long double p  = 2.0L * boost::math::cdf(boost::math::complement(t_dist, tv));
			pvals.push_back(p);
		}

		// Pack vec (std::vector<double>) to match your ThreadResult API
		vector<double> vec(P);
		Eigen::VectorXd::Map(&vec[0], P) = vec_eig;

		local_results.push_back({k, std::move(vec), num_bits_set, std::move(pvals)});
	}

	// Lock and merge local results into the shared results
	pthread_mutex_lock(data->mutex);
	data->results->insert(data->results->end(), local_results.begin(), local_results.end());
	pthread_mutex_unlock(data->mutex);

	pthread_exit(nullptr);
}
/* ======================== END UPDATED process_chunk ======================== */

int process_phenotype_scores(vector<kmer> &matrix_buf, vector<CharString> &accessionNamesInPA,
		             map<CharString, vector<double>> &phenotypes, int num_phenoms,
			     vector<int> &pheno_to_accession_map, int threads, vector<ThreadResult> &results,
			     map<CharString, vector<double>> &population_structure)
{
	const int NUM_THREADS = options.threads;
	pthread_t mythreads[NUM_THREADS];
	ThreadData thread_data[NUM_THREADS];
	pthread_mutex_t mutex;
	pthread_mutex_init(&mutex, nullptr);

	size_t chunk_size = matrix_buf.size() / NUM_THREADS;

	for (int t = 0; t < NUM_THREADS; ++t)
	{
        	thread_data[t] = {
			&matrix_buf, &accessionNamesInPA, &phenotypes, &population_structure, &pheno_to_accession_map,
            		num_phenoms, t * chunk_size, (t == NUM_THREADS - 1) ? matrix_buf.size() : (t + 1) * chunk_size,
	    		&results, &mutex
        	};
        	pthread_create(&mythreads[t], nullptr, process_chunk, &thread_data[t]);
    	}

    	for (int t = 0; t < NUM_THREADS; ++t)
	{
        	pthread_join(mythreads[t], nullptr);
    	}

    	pthread_mutex_destroy(&mutex);

    	return 0;
}

int printOneThreadResult(const ThreadResult &r, vector<int> &pheno_to_accession_map, int num_accessions, ModifyStringOptions options)
{
		// decode and print kmer
		string kmer;
		decode(r.k_value.k, kmer, 31);

		cout << kmer << "\t";

		// print the phenotype scores
		for(auto v : r.vec)
		{
			cout << v << "\t";
		}

		// print the number of bits that were set
		cout << r.num_bits_set << "\t";
		cout << std::scientific << setprecision(6);
		for(auto v : r.pvals)
                {
                        cout << v << "\t";
                }
		cout << std::defaultfloat;

		if(options.displayPA == true)
		{
			// experimental:
			// print out the PA bits of ONLY the accession in the
			// phenotype file
                	for(auto i : pheno_to_accession_map)
			{
				int byte_to_edit = i / 64;
				int bit_to_edit = i % 64;
				std::bitset<64> x(r.k_value.bits[byte_to_edit]);
				cout << x[bit_to_edit];
			}
			cout << "\t";

			// print the whole PA bits
			int size = r.k_value.bits.size();
			for(int i = 0; i < size-1; i++)
			{
				//get bitset reverse it to little endian for readability
				std::bitset<64> x(reverseBits(r.k_value.bits[i]));
				cout << x;
			}

			// process the last bitset which could be shorter than 64bit
			int bits_to_read = num_accessions - ((size - 1) * 64);
			//Don't reverse this because addressing individual bits in a bitset
			//follows Big Endian
			std::bitset<64> x(r.k_value.bits[size - 1]);
	
			for(int i = 0; i < bits_to_read; i++)
			{
				cout << x[i];
			}
		}

		cout << endl; // new line
	return 0;
}

static void printResult(vector<ThreadResult> &results, vector<int> &pheno_to_accession_map, int num_accessions, ModifyStringOptions options)
{
	for(auto &r : results)
		printOneThreadResult(r, pheno_to_accession_map, num_accessions, options);
}

static void sortAndPrintKept(vector<HitRow> &kept, vector<int> &pheno_to_accession_map, int num_accessions, ModifyStringOptions options)
{
	sort(kept.begin(), kept.end(), [](const HitRow &a, const HitRow &b) {
			if (a.min_p != b.min_p) return a.min_p < b.min_p;
			return a.row.k_value.k < b.row.k_value.k;
	});
	for(const auto &h : kept)
	{
		printOneThreadResult(h.row, pheno_to_accession_map, num_accessions, options);	
	}
}


int work(vector<ifstream> &fileStreams, vector<CharString> &matrixFilenames, map<CharString, vector<double>> &phenotypes, 
	 vector<CharString> &accession_names, vector<CharString> &phenotypeNames, vector<int> &pheno_to_accession_map,
	 map<CharString, vector<double>> &population_structure, ModifyStringOptions options) 
{
	int counter = 0;
	int num_mb = options.blocks; 
	vector<kmer> matrix_buf;
	vector<uint64_t> buffer;
	vector<ThreadResult> results;
	vector<HitRow> kept;
	do
	{
		auto start = high_resolution_clock::now();
		matrix_buf.clear();
		auto stop = high_resolution_clock::now();
		auto duration = duration_cast<seconds>(stop - start);
		cerr << "Clearing previous buffer " << duration.count() << "s" << endl;

		// read from your files in num_mb blocks of 1MB
		start = high_resolution_clock::now();
		readLineFromAllFilesBuf(fileStreams, matrixFilenames.size(), matrix_buf, num_mb, buffer);
		stop = high_resolution_clock::now();
		duration = duration_cast<seconds>(stop - start);
		cerr << "Read " << num_mb << " block(s) of 1MB in " << duration.count() << "s" << endl;

		// now we actually process something
		start = high_resolution_clock::now();
		process_phenotype_scores(matrix_buf, accession_names, phenotypes, phenotypeNames.size(), pheno_to_accession_map, options.threads, results, population_structure);
		stop = high_resolution_clock::now();
		duration = duration_cast<seconds>(stop - start);
		cerr << "Time to process that block " << duration.count() << "s " << results.size() << endl;

		// print results and clear the results buffer
		if(options.print_all)
		{
			printResult(results, pheno_to_accession_map, accession_names.size(), options);
		}
		else
		{
			for(auto &r : results)
			{
				kept.push_back(HitRow{minPhenotypeP(r), std::move(r)});

			}
			keepSmallestByMinP(kept, options.top_n);
		}
		results.clear();

		counter++;

	} while(matrix_buf.size() > 0);

	if (!options.print_all)
	{
		cerr << "Writing " << kept.size() << " k-mer row(s), sorted by min p-value (cap " << options.top_n << ")" << endl;
		sortAndPrintKept(kept, pheno_to_accession_map, accession_names.size(), options);
	}

	return 0;
}

// this function creates and opens the file streams, initiates the work and then closes them.
int process(vector<CharString> &matrixFilenames, vector<CharString> &accession_names,
	    map<CharString, vector<double>> &phenotypes, vector<CharString> &phenotypeNames,
	    vector<int> &pheno_to_accession_map, map<CharString, vector<double>> &population_structure,
	    ModifyStringOptions options)
{
	// open files
	vector<ifstream> fileStreams;
	fileStreams.resize(matrixFilenames.size());
	openAllFiles(fileStreams, matrixFilenames.size(), matrixFilenames);

	work(fileStreams, matrixFilenames, phenotypes, accession_names, phenotypeNames, pheno_to_accession_map, population_structure, options);

	cerr << "Finished" << endl;

	// close files
	closeAllFiles(fileStreams, matrixFilenames.size(), matrixFilenames);

	return 0;
}

vector<int> createPheno2AM(vector<CharString> accession_names, map<CharString, vector<double>> phenotypes)
{
	vector<int> pheno_to_accession_map;

	for(int a = 0; a < accession_names.size(); a++)
	{	
		if (phenotypes.find(accession_names[a]) != phenotypes.end())
		{
			pheno_to_accession_map.push_back(a);
		}
	}

	return pheno_to_accession_map;
}

/*
This function takes the population structure file and puts it into memory. 
*/
int readPopulationStructure(CharString popFilename,
                      	    map<CharString, vector<double>> &v,
                            vector<CharString> phenotypeNames)
{
        string line;
        ifstream file(toCString(popFilename));
        if (file.is_open())
        {
                int count = 0;
                while (getline(file, line))
                {
                        //cout << line << endl;
                        std::vector<std::string> tokens;
                        std::istringstream iss(line);
                        std::string token;
                        while(std::getline(iss, token, '\t'))
                        {
                                tokens.push_back(token);
                        }

                        // list of phenotype names
                        if(count == 0)
                        {
                                for(int i = 1; i < tokens.size(); i++)
                                {
                                        phenotypeNames.push_back(tokens[i]);
                                }
                        }
                        else // the phenotype scores for each accession
                        {
                                vector<double> scores;
                                for(int i = 1; i < tokens.size(); i++)
                                {
                                        scores.push_back(stod(tokens[i]));
                                }
                                v.insert({tokens[0], scores});
                        }
                        count++;
                }
                file.close();
        }

	/*
	for(auto i : v)
	{
		cout << i.first << "\t";
		for(auto j : i.second)
		{
			cout << j << "\t";
		}
		cout << endl;
	}
	*/

        return 0;
}

/* A basic template to get up and running quickly
   		./kmer_pa_matrix_pa_pheno_score -k unified_list.txt \
 		        			-s 31 -p watkins_wheatblast_phenotypes.txt \
 		        			-i matrix_list.txt \
						-p population matrix
*/
int main(int argc, char const ** argv)
{
	//parse our options
	//ModifyStringOptions options; //I've made options global
	ArgumentParser::ParseResult res = parseCommandLine(options,argc, argv);
	if(res != ArgumentParser::PARSE_OK){
		return res == ArgumentParser::PARSE_ERROR;
	}

	// get list of accessions
	vector<CharString> accession_names = createFileList(options.kmerDatabasesFilenames);

	// get phenotypes
	map<CharString, vector<double>> phenotypes;
	vector<CharString> phenotypeNames;
	readPhenotypeList(options.phenotypeFilename, phenotypes, phenotypeNames);

	// what we need is a vector of mappings from the phenotype name to the location in kmer_dbs
	vector<int> pheno_to_accession_map = createPheno2AM(accession_names, phenotypes);

	// get population structure
	map<CharString, vector<double>> population_structure;
	readPopulationStructure(options.popFilename, population_structure, phenotypeNames);

	// get list of matrix files
	vector<CharString> matrixFilenames = createFileList(options.outputFilename);

	process(matrixFilenames, accession_names, phenotypes, phenotypeNames, pheno_to_accession_map, population_structure, options);

	return 0;
}

