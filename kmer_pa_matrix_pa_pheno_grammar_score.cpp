/*
 *  kmer_search
 *  Written by Martin Vickers @ John Innes Centre
 *  martin.vickers @ jic dot ac dot uk
 *
 *  Variant: GRAMMAR/EMMA-style optimized initial k-mer scoring
 *  Implements the monotonic score described in Voichek & Weigel (2020)
 *  Supplementary Note: "Optimizing initial k-mer scoring".
 *
 *  This program is intended as a fast initial scorer/filter (approximate),
 *  not an exact association p-value calculator.
 */

#include <iostream>
#include <stdlib.h>
#include <stdio.h>
#include <chrono>
#include <fstream>
#include <sstream>
#include <unistd.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <queue>
#include <algorithm>
#include <limits>
#include <cmath>
#include <cstdint>
#include <bitset>
#include <pthread.h>
#include <Eigen/Dense>

using namespace std;
using namespace std::chrono;

struct ModifyStringOptions
{
	string kmerDatabasesFilenames;
	string phenotypeFilename;
	int kmer_size;
	string outputFilename; // matrix list
	string popFilename;
	string kinshipFilename;
	int threads = 1;
	int blocks = 1;
	int top_n = 1000000;
	bool print_all = false;
	bool displayPA = false;
};

ModifyStringOptions options; // global

struct kmer
{
	uint64_t k;
	vector<uint64_t> bits;
};

static void printHelpAndExit(const char *prog, int code)
{
	cerr
		<< "Usage:\n"
		<< "  " << prog << " -k accessions.txt -p phenotypes.txt -i matrix_list.txt -pop pcs.txt -K kinship.txt [OPTIONS]\n\n"
		<< "Required:\n"
		<< "  -k, --kmer-databases                 accession list file (order must match PA and kinship)\n"
		<< "  -p, --phenotype-file                 phenotype file (TSV)\n"
		<< "  -s, --kmer-size                      k-mer size\n"
		<< "  -i, --input-matrix-file              list of PA shard filenames (binary)\n"
		<< "  --pop, --population-structure-file   population covariates (needs >=2 PCs)\n"
		<< "  -K, --kinship-matrix-file            kinship matrix (text), first line N<TAB>N then N*N values\n\n"
		<< "Options:\n"
		<< "  -t, --threads INT    default 1\n"
		<< "  -b, --blocks INT     default 1 (1MB blocks)\n"
		<< "  -N, --top-n INT      default 1000000 (largest max-score rows)\n"
		<< "  -a, --print-all      print all scored rows (no top-n)\n"
		<< "  -d, --display        also print PA bits\n";
	exit(code);
}

static int parseCommandLine(ModifyStringOptions &opt, int argc, char const **argv)
{
	if(argc < 2) printHelpAndExit(argv[0], 1);

	for(int i = 1; i < argc; i++)
	{
		const string a = argv[i];
		auto need = [&](const string &flag) -> const char* {
			if(i + 1 >= argc)
			{
				cerr << "Error: missing value for " << flag << endl;
				exit(1);
			}
			return argv[++i];
		};

		if(a == "-h" || a == "--help") printHelpAndExit(argv[0], 0);
		else if(a == "-k" || a == "--kmer-databases") opt.kmerDatabasesFilenames = need(a);
		else if(a == "-p" || a == "--phenotype-file") opt.phenotypeFilename = need(a);
		else if(a == "-s" || a == "--kmer-size") opt.kmer_size = atoi(need(a));
		else if(a == "-i" || a == "--input-matrix-file") opt.outputFilename = need(a);
		else if(a == "--pop" || a == "--population-structure-file") opt.popFilename = need(a);
		else if(a == "-K" || a == "--kinship-matrix-file") opt.kinshipFilename = need(a);
		else if(a == "-t" || a == "--threads") opt.threads = atoi(need(a));
		else if(a == "-b" || a == "--blocks") opt.blocks = atoi(need(a));
		else if(a == "-N" || a == "--top-n") opt.top_n = atoi(need(a));
		else if(a == "-a" || a == "--print-all") opt.print_all = true;
		else if(a == "-d" || a == "--display") opt.displayPA = true;
		else
		{
			cerr << "Error: unknown option: " << a << endl;
			printHelpAndExit(argv[0], 1);
		}
	}

	if(opt.kmerDatabasesFilenames.empty() || opt.phenotypeFilename.empty() ||
	   opt.outputFilename.empty() || opt.popFilename.empty() || opt.kinshipFilename.empty() ||
	   opt.kmer_size <= 0)
	{
		cerr << "Error: missing required arguments.\n";
		printHelpAndExit(argv[0], 1);
	}
	if(opt.threads < 1) opt.threads = 1;
	if(opt.blocks < 1) opt.blocks = 1;
	if(opt.top_n < 1) opt.top_n = 1;
	return 0;
}

int encode(const std::string& kmer, unsigned long long int& x_ull)
{
	x_ull = 0;
	for (size_t i = 0; i < kmer.length(); ++i)
	{
		char nucleotide = kmer[i];
		switch (nucleotide)
		{
			case 'A': break;
			case 'G': x_ull |= (1ULL << (2*i + 1)); break;
			case 'C': x_ull |= (1ULL << (2*i)); break;
			case 'T':
				x_ull |= (1ULL << (2*i));
				x_ull |= (1ULL << (2*i + 1));
				break;
			default: return 1;
		}
	}
	return 0;
}

int decode(const unsigned long long int& x_ull, std::string& kmer, uint32_t kmer_length)
{
	kmer.clear();
	for (size_t i = 0; i < kmer_length; ++i)
	{
		unsigned long long int mask = 3ULL << (2*i);
		unsigned long long int nucleotide_bits = (x_ull & mask) >> (2*i);
		switch (nucleotide_bits)
		{
			case 0: kmer += 'A'; break;
			case 1: kmer += 'C'; break;
			case 2: kmer += 'G'; break;
			case 3: kmer += 'T'; break;
			default: return 1;
		}
	}
	return 0;
}

vector<string> createFileList(const string &filename)
{
	vector<string> v;
	string line;
	ifstream file(filename);
	if (file.is_open())
	{
		while (getline(file, line))
			v.push_back(line);
		file.close();
	}
	return v;
}

int readPhenotypeList(const string &phenotypesFilename,
                      map<string, vector<double>> &v,
                      vector<string> &phenotypeNames)
{
	string line;
	ifstream file(phenotypesFilename);
	if (!file.is_open()) return 1;

	int count = 0;
	while (getline(file, line))
	{
		std::vector<std::string> tokens;
		std::istringstream iss(line);
		std::string token;
		while(std::getline(iss, token, '\t'))
			tokens.push_back(token);

		if (tokens.empty()) continue;

		if(count == 0)
		{
			for(size_t i = 1; i < tokens.size(); i++)
				phenotypeNames.push_back(tokens[i]);
		}
		else
		{
			vector<double> scores;
			scores.reserve(tokens.size() > 0 ? tokens.size()-1 : 0);
			for(size_t i = 1; i < tokens.size(); i++)
				scores.push_back(stod(tokens[i]));
			v.insert({tokens[0], scores});
		}
		count++;
	}
	file.close();
	return 0;
}

int readPopulationStructure(const string &popFilename,
                            map<string, vector<double>> &v)
{
	string line;
	ifstream file(popFilename);
	if (!file.is_open()) return 1;

	int count = 0;
	while (getline(file, line))
	{
		std::vector<std::string> tokens;
		std::istringstream iss(line);
		std::string token;
		while(std::getline(iss, token, '\t'))
			tokens.push_back(token);

		if(tokens.empty()) continue;
		if(count == 0) { count++; continue; } // header

		vector<double> scores;
		for(size_t i = 1; i < tokens.size(); i++)
			scores.push_back(stod(tokens[i]));
		v.insert({tokens[0], scores});
		count++;
	}
	file.close();
	return 0;
}

vector<int> createPheno2AM(const vector<string> &accession_names,
                           const map<string, vector<double>> &phenotypes)
{
	vector<int> pheno_to_accession_map;
	for(int a = 0; a < (int)accession_names.size(); a++)
	{
		if (phenotypes.find(accession_names[a]) != phenotypes.end())
			pheno_to_accession_map.push_back(a);
	}
	return pheno_to_accession_map;
}

uint64_t reverseBits(uint64_t n)
{
	std::bitset<64> bits(n);
	string s = bits.to_string();
	reverse(s.begin(), s.end());
	return std::bitset<64>(s).to_ullong();
}

int openAllFiles(vector<ifstream> &fileStreams, int numFiles, const vector<string> &filenames)
{
	for (int i = 0; i < numFiles; i++)
	{
		fileStreams[i].open(filenames[i], std::ios::binary);
		if (!fileStreams[i])
		{
			cerr << "Error opening file: " << filenames[i] << std::endl;
			return 1;
		}
	}
	return 0;
}

int closeAllFiles(vector<ifstream> &fileStreams, int numFiles, const vector<string> &filenames)
{
	for (int i = 0; i < numFiles; i++)
	{
		fileStreams[i].close();
		cerr << "Closed\t" << filenames[i] << endl;
	}
	return 0;
}

int readLineFromAllFilesBuf(vector<ifstream> &fileStreams, int numFiles, vector<kmer> &matrix_buf_vec, int mb, vector<uint64_t> &buffer)
{
	const size_t buffer_size = 1 * 1024 * 1024;
	if(buffer.size() < buffer_size) buffer.resize(buffer_size);

	for(int i = 0; i < numFiles; i++)
	{
		int kmer_counter = 0;
		for(int m = 0; m < mb; m++)
		{
			size_t read_count = fileStreams[i].read(reinterpret_cast<char*>(buffer.data()), buffer_size * sizeof(uint64_t)).gcount() / sizeof(uint64_t);
			if (read_count == 0) break;
			for(size_t j = 0; j < read_count; j+=2)
			{
				uint64_t k = buffer[j];
				uint64_t b = buffer[j+1];
				if(i == 0)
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

static int readKinshipMatrix(const string &kinshipFilename, Eigen::MatrixXd &K)
{
	ifstream file(kinshipFilename);
	if(!file.is_open())
	{
		cerr << "Error opening kinship file: " << kinshipFilename << endl;
		return 1;
	}

	int nrows = 0, ncols = 0;
	file >> nrows >> ncols;
	if(!file.good() || nrows <= 0 || ncols <= 0 || nrows != ncols)
	{
		cerr << "Error: kinship file header must be: N<TAB>N with N>0 (square matrix)." << endl;
		return 1;
	}

	K.resize(nrows, ncols);
	for(int i = 0; i < nrows; i++)
	{
		for(int j = 0; j < ncols; j++)
		{
			double v;
			file >> v;
			if(!file.good())
			{
				cerr << "Error reading kinship matrix value at (" << i << "," << j << ")." << endl;
				return 1;
			}
			K(i,j) = v;
		}
	}
	return 0;
}

static inline double clamp_positive(double x, double minv)
{
	return x < minv ? minv : x;
}

// EMMA/REML log-likelihood as function of delta = sigma_e^2 / sigma_g^2
// Uses eigendecomposition K = U diag(s) U^T.
static double emma_reml_loglik(const Eigen::VectorXd &s,
                               const Eigen::MatrixXd &U,
                               const Eigen::MatrixXd &X,
                               const Eigen::VectorXd &y,
                               double delta)
{
	const int n = (int)y.size();
	const int p = (int)X.cols();

	// Rotate
	Eigen::VectorXd y_t = U.transpose() * y;        // (n)
	Eigen::MatrixXd X_t = U.transpose() * X;        // (n x p)

	Eigen::VectorXd w = (s.array() + delta).inverse();  // diag(V)^-1 in rotated space

	// Compute XtViX and XtViy efficiently via weights
	Eigen::MatrixXd XtViX(p, p);
	XtViX.setZero();
	Eigen::VectorXd XtViy(p);
	XtViy.setZero();

	for(int i = 0; i < n; i++)
	{
		const double wi = w[i];
		XtViy.noalias() += X_t.row(i).transpose() * (wi * y_t[i]);
		XtViX.noalias() += (wi * X_t.row(i).transpose()) * X_t.row(i);
	}

	// Invert XtViX
	Eigen::LLT<Eigen::MatrixXd> llt(XtViX);
	if(llt.info() != Eigen::Success)
		return -std::numeric_limits<double>::infinity();

	const Eigen::MatrixXd XtViX_inv = llt.solve(Eigen::MatrixXd::Identity(p,p));
	const Eigen::VectorXd beta = XtViX_inv * XtViy;

	// yPy = y^T Vi y - (X^T Vi y)^T (X^T Vi X)^-1 (X^T Vi y)
	double yViY = 0.0;
	for(int i = 0; i < n; i++) yViY += w[i] * y_t[i] * y_t[i];
	const double quad = XtViy.dot(beta);
	const double yPy = yViY - quad;

	const int df = n - p;
	if(df <= 0) return -std::numeric_limits<double>::infinity();

	// log|V| up to constant sigma_g^2: sum log(s_i + delta)
	double logdetV = 0.0;
	for(int i = 0; i < n; i++) logdetV += std::log(s[i] + delta);

	// log|XtViX|
	double logdetXtViX = 0.0;
	// from Cholesky: XtViX = L L^T => logdet = 2*sum(log(diag(L)))
	const auto &L = llt.matrixL();
	for(int i = 0; i < p; i++) logdetXtViX += 2.0 * std::log(clamp_positive(L(i,i), 1e-300));

	// sigma_g^2_hat = yPy/df (up to constant)
	const double sigma2 = yPy / (double)df;
	if(!(sigma2 > 0.0)) return -std::numeric_limits<double>::infinity();

	// REML loglik (constant terms omitted are irrelevant for maximizing delta)
	// -0.5*( logdetV + logdetXtViX + df*log(sigma2) )
	return -0.5 * (logdetV + logdetXtViX + (double)df * std::log(sigma2));
}

static double fit_delta_logspace(const Eigen::VectorXd &s,
                                 const Eigen::MatrixXd &U,
                                 const Eigen::MatrixXd &X,
                                 const Eigen::VectorXd &y)
{
	// Coarse grid in log10(delta), then refine with golden section on log(delta).
	const double lo = -5.0;  // 1e-5
	const double hi =  5.0;  // 1e5
	const int grid = 81;

	double best_log10 = 0.0;
	double best_ll = -std::numeric_limits<double>::infinity();
	for(int i = 0; i < grid; i++)
	{
		const double t = lo + (hi - lo) * (double)i / (double)(grid - 1);
		const double delta = std::pow(10.0, t);
		const double ll = emma_reml_loglik(s, U, X, y, delta);
		if(ll > best_ll)
		{
			best_ll = ll;
			best_log10 = t;
		}
	}

	// Bracket around best point
	double a = std::max(lo, best_log10 - 0.5);
	double b = std::min(hi, best_log10 + 0.5);

	// Golden section search on x = log10(delta)
	const double gr = (std::sqrt(5.0) - 1.0) / 2.0;
	double c = b - gr * (b - a);
	double d = a + gr * (b - a);
	double fc = emma_reml_loglik(s, U, X, y, std::pow(10.0, c));
	double fd = emma_reml_loglik(s, U, X, y, std::pow(10.0, d));

	for(int iter = 0; iter < 60; iter++)
	{
		if(fc > fd)
		{
			b = d;
			d = c;
			fd = fc;
			c = b - gr * (b - a);
			fc = emma_reml_loglik(s, U, X, y, std::pow(10.0, c));
		}
		else
		{
			a = c;
			c = d;
			fc = fd;
			d = a + gr * (b - a);
			fd = emma_reml_loglik(s, U, X, y, std::pow(10.0, d));
		}
		if(std::abs(b - a) < 1e-4) break;
	}

	const double best = (fc > fd) ? c : d;
	return std::pow(10.0, best);
}

// Compute transformed phenotype vector t = V^{-1} (y - X b_hat), where V = K + delta*I (up to sigma_g^2)
static int compute_transformed_phenotype(const Eigen::VectorXd &s,
                                         const Eigen::MatrixXd &U,
                                         const Eigen::MatrixXd &X,
                                         const Eigen::VectorXd &y,
                                         double delta,
                                         Eigen::VectorXd &t_out)
{
	const int n = (int)y.size();
	const int p = (int)X.cols();

	// Rotate
	const Eigen::VectorXd y_t = U.transpose() * y;
	const Eigen::MatrixXd X_t = U.transpose() * X;
	const Eigen::VectorXd w = (s.array() + delta).inverse();

	// XtViX and XtViy
	Eigen::MatrixXd XtViX(p, p);
	XtViX.setZero();
	Eigen::VectorXd XtViy(p);
	XtViy.setZero();
	for(int i = 0; i < n; i++)
	{
		const double wi = w[i];
		XtViy.noalias() += X_t.row(i).transpose() * (wi * y_t[i]);
		XtViX.noalias() += (wi * X_t.row(i).transpose()) * X_t.row(i);
	}
	Eigen::LLT<Eigen::MatrixXd> llt(XtViX);
	if(llt.info() != Eigen::Success) return 1;
	const Eigen::VectorXd beta = llt.solve(XtViy);

	// residual in rotated space: r_t = y_t - X_t beta
	Eigen::VectorXd r_t = y_t - X_t * beta;

	// apply Vi: t_t = w .* r_t
	Eigen::VectorXd t_t = w.array() * r_t.array();

	// rotate back
	t_out = U * t_t;
	return 0;
}

struct ThreadResult
{
	kmer k_value;
	vector<double> scores; // per phenotype: monotonic GRAMMAR score
	int num_bits_set;
};

static double maxScore(const ThreadResult &r)
{
	double m = -std::numeric_limits<double>::infinity();
	for(double v : r.scores) if(v > m) m = v;
	return m;
}

struct HitRow
{
	double max_score;
	ThreadResult row;
};

static void keepLargestByMaxScore(vector<HitRow> &v, int n)
{
	if(n < 1 || (int)v.size() <= n) return;
	nth_element(v.begin(), v.begin() + n, v.end(),
	            [](const HitRow &a, const HitRow &b){ return a.max_score > b.max_score; });
	v.resize((size_t)n);
}

struct ThreadData
{
	vector<kmer> *matrix_buf;
	vector<int> *pheno_to_accession_map;
	const Eigen::MatrixXd *T;          // (N x P) transformed phenotype vectors
	const Eigen::RowVectorXd *sumT;    // (1 x P)
	int P;
	size_t start_idx, end_idx;
	vector<ThreadResult> *results;
	pthread_mutex_t *mutex;
};

static void *process_chunk(void *arg)
{
	ThreadData *data = static_cast<ThreadData *>(arg);
	vector<kmer> &matrix_buf = *data->matrix_buf;
	vector<int> &pheno_to_accession_map = *data->pheno_to_accession_map;
	const int P = data->P;
	const int N = (int)pheno_to_accession_map.size();
	const Eigen::MatrixXd &T = *data->T;
	const Eigen::RowVectorXd &sumT = *data->sumT;

	// Precompute bit addressing for the phenotype-mapped individuals
	std::vector<int>      word_idx(N);
	std::vector<uint64_t> bit_mask(N);
	for(int r = 0; r < N; r++)
	{
		const int i = pheno_to_accession_map[r];
		word_idx[r] = i >> 6;
		bit_mask[r] = (1ULL << (i & 63));
	}

	vector<ThreadResult> local_results;
	local_results.reserve(data->end_idx - data->start_idx);

	Eigen::RowVectorXd sumTx = Eigen::RowVectorXd::Zero(P);

	for (size_t idx = data->start_idx; idx < data->end_idx; ++idx)
	{
		auto &k = matrix_buf[idx];
		int A = 0;
		sumTx.setZero();

		for(int r = 0; r < N; r++)
		{
			const bool present = (k.bits[word_idx[r]] & bit_mask[r]) != 0ULL;
			if(!present) continue;
			A++;
			sumTx.noalias() += T.row(r);
		}

		if(A == 0 || A == N) continue;

		const double denom = (double)A - ((double)A * (double)A) / (double)N;
		if(denom <= 0.0) continue;

		vector<double> scores;
		scores.reserve((size_t)P);
		const double c = (double)A / (double)N;
		for(int v = 0; v < P; v++)
		{
			// Supplement monotonic score:
			// (sum_i x_i t_i - (sum_i x_i)(sum_i t_i)/N)^2 / (sum_i x_i - (sum_i x_i)^2/N)
			const double B = sumTx[v];
			const double num = B - c * sumT[v];
			const double sc = (num * num) / denom;
			scores.push_back(sc);
		}

		local_results.push_back({k, std::move(scores), A});
	}

	pthread_mutex_lock(data->mutex);
	data->results->insert(data->results->end(), local_results.begin(), local_results.end());
	pthread_mutex_unlock(data->mutex);

	pthread_exit(nullptr);
}

static int process_scores(vector<kmer> &matrix_buf,
                          vector<int> &pheno_to_accession_map,
                          const Eigen::MatrixXd &T,
                          const Eigen::RowVectorXd &sumT,
                          int P,
                          int threads,
                          vector<ThreadResult> &results)
{
	const int NUM_THREADS = threads;
	pthread_t mythreads[NUM_THREADS];
	ThreadData thread_data[NUM_THREADS];
	pthread_mutex_t mutex;
	pthread_mutex_init(&mutex, nullptr);

	size_t chunk_size = matrix_buf.size() / (size_t)NUM_THREADS;
	for (int t = 0; t < NUM_THREADS; ++t)
	{
		thread_data[t] = {
			&matrix_buf,
			&pheno_to_accession_map,
			&T,
			&sumT,
			P,
			(size_t)t * chunk_size,
			(t == NUM_THREADS - 1) ? matrix_buf.size() : (size_t)(t + 1) * chunk_size,
			&results,
			&mutex
		};
		pthread_create(&mythreads[t], nullptr, process_chunk, &thread_data[t]);
	}

	for (int t = 0; t < NUM_THREADS; ++t)
		pthread_join(mythreads[t], nullptr);

	pthread_mutex_destroy(&mutex);
	return 0;
}

static int printOne(const ThreadResult &r,
                    int num_accessions,
                    const vector<int> &pheno_to_accession_map,
                    const ModifyStringOptions &options)
{
	string kmer_s;
	decode(r.k_value.k, kmer_s, (uint32_t)options.kmer_size);
	cout << kmer_s << "\t";
	for(double v : r.scores) cout << v << "\t";
	cout << r.num_bits_set;

	if(options.displayPA)
	{
		cout << "\t";
		for(int i : pheno_to_accession_map)
		{
			int word = i / 64;
			int bit = i % 64;
			std::bitset<64> x(r.k_value.bits[word]);
			cout << x[bit];
		}
		cout << "\t";

		const int size = (int)r.k_value.bits.size();
		for(int i = 0; i < size-1; i++)
		{
			std::bitset<64> x(reverseBits(r.k_value.bits[i]));
			cout << x;
		}
		const int bits_to_read = num_accessions - ((size - 1) * 64);
		std::bitset<64> x(r.k_value.bits[size - 1]);
		for(int i = 0; i < bits_to_read; i++) cout << x[i];
	}

	cout << "\n";
	return 0;
}

static void sortAndPrintKept(vector<HitRow> &kept,
                             int num_accessions,
                             const vector<int> &pheno_to_accession_map,
                             const ModifyStringOptions &options)
{
	sort(kept.begin(), kept.end(), [](const HitRow &a, const HitRow &b){
		if(a.max_score != b.max_score) return a.max_score > b.max_score;
		return a.row.k_value.k < b.row.k_value.k;
	});
	for(const auto &h : kept)
		printOne(h.row, num_accessions, pheno_to_accession_map, options);
}

static int work(vector<ifstream> &fileStreams,
                vector<string> &matrixFilenames,
                const Eigen::MatrixXd &T,
                const Eigen::RowVectorXd &sumT,
                int P,
                vector<int> &pheno_to_accession_map,
                int num_accessions,
                ModifyStringOptions options)
{
	int counter = 0;
	const int num_mb = options.blocks;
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

		start = high_resolution_clock::now();
		readLineFromAllFilesBuf(fileStreams, (int)matrixFilenames.size(), matrix_buf, num_mb, buffer);
		stop = high_resolution_clock::now();
		duration = duration_cast<seconds>(stop - start);
		cerr << "Read " << num_mb << " block(s) of 1MB in " << duration.count() << "s" << endl;

		start = high_resolution_clock::now();
		process_scores(matrix_buf, pheno_to_accession_map, T, sumT, P, options.threads, results);
		stop = high_resolution_clock::now();
		duration = duration_cast<seconds>(stop - start);
		cerr << "Time to score that block " << duration.count() << "s, rows=" << results.size() << endl;

		if(options.print_all)
		{
			for(const auto &r : results)
				printOne(r, num_accessions, pheno_to_accession_map, options);
		}
		else
		{
			for(auto &r : results)
				kept.push_back(HitRow{maxScore(r), std::move(r)});
			keepLargestByMaxScore(kept, options.top_n);
		}
		results.clear();
		counter++;

	} while(matrix_buf.size() > 0);

	if(!options.print_all)
	{
		cerr << "Writing " << kept.size() << " k-mer row(s), sorted by max score (cap " << options.top_n << ")" << endl;
		sortAndPrintKept(kept, num_accessions, pheno_to_accession_map, options);
	}

	return 0;
}

static int process(vector<string> &matrixFilenames,
                   vector<int> &pheno_to_accession_map,
                   const Eigen::MatrixXd &T,
                   const Eigen::RowVectorXd &sumT,
                   int P,
                   int num_accessions,
                   ModifyStringOptions options)
{
	vector<ifstream> fileStreams;
	fileStreams.resize(matrixFilenames.size());
	if(openAllFiles(fileStreams, (int)matrixFilenames.size(), matrixFilenames) != 0) return 1;
	work(fileStreams, matrixFilenames, T, sumT, P, pheno_to_accession_map, num_accessions, options);
	cerr << "Finished" << endl;
	closeAllFiles(fileStreams, (int)matrixFilenames.size(), matrixFilenames);
	return 0;
}

int main(int argc, char const ** argv)
{
	if(parseCommandLine(options, argc, argv) != 0) return 1;

	// accession order (PA matrix order)
	vector<string> accession_names = createFileList(options.kmerDatabasesFilenames);
	if(accession_names.empty())
	{
		cerr << "Error: accession list is empty." << endl;
		return 1;
	}

	// phenotypes
	map<string, vector<double>> phenotypes;
	vector<string> phenotypeNames;
	if(readPhenotypeList(options.phenotypeFilename, phenotypes, phenotypeNames) != 0)
	{
		cerr << "Error reading phenotype file." << endl;
		return 1;
	}
	if(phenotypeNames.empty())
	{
		cerr << "Error: no phenotype columns found." << endl;
		return 1;
	}

	// mapping (use only accessions with phenotypes)
	vector<int> pheno_to_accession_map = createPheno2AM(accession_names, phenotypes);
	if(pheno_to_accession_map.size() < 5)
	{
		cerr << "Error: too few accessions with phenotypes (" << pheno_to_accession_map.size() << ")." << endl;
		return 1;
	}

	// population structure / covariates (use first 2 PCs)
	map<string, vector<double>> population_structure;
	if(readPopulationStructure(options.popFilename, population_structure) != 0)
	{
		cerr << "Error reading population structure file." << endl;
		return 1;
	}

	// kinship matrix
	Eigen::MatrixXd Kfull;
	if(readKinshipMatrix(options.kinshipFilename, Kfull) != 0) return 1;
	if(Kfull.rows() != (int)accession_names.size())
	{
		cerr << "Error: kinship matrix N=" << Kfull.rows()
		     << " but accession list has " << accession_names.size()
		     << ". They must match order and size." << endl;
		return 1;
	}

	const int N = (int)pheno_to_accession_map.size();
	const int P = (int)phenotypeNames.size();

	// Build subset K, phenotype matrix Y, covariates X
	Eigen::MatrixXd K(N, N);
	Eigen::MatrixXd X(N, 3);
	Eigen::MatrixXd Y(N, P);

	for(int r = 0; r < N; r++)
	{
		const int i = pheno_to_accession_map[r];
		const string &acc = accession_names[i];

		auto itp = population_structure.find(acc);
		if(itp == population_structure.end() || itp->second.size() < 2)
		{
			cerr << "Error: missing population structure PCs for accession: " << acc << endl;
			return 1;
		}
		X(r,0) = 1.0;
		X(r,1) = itp->second[0];
		X(r,2) = itp->second[1];

		auto it = phenotypes.find(acc);
		if(it == phenotypes.end() || (int)it->second.size() < P)
		{
			cerr << "Error: missing phenotype vector for accession: " << acc << endl;
			return 1;
		}
		for(int v = 0; v < P; v++) Y(r,v) = it->second[v];

		for(int c = 0; c < N; c++)
		{
			const int j = pheno_to_accession_map[c];
			K(r,c) = Kfull(i,j);
		}
	}

	// Eigendecompose K once
	Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(K);
	if(es.info() != Eigen::Success)
	{
		cerr << "Error: eigendecomposition of kinship matrix failed." << endl;
		return 1;
	}
	const Eigen::VectorXd s = es.eigenvalues();
	const Eigen::MatrixXd U = es.eigenvectors();

	// For each phenotype, fit delta and compute transformed phenotype t
	Eigen::MatrixXd T(N, P);
	Eigen::RowVectorXd sumT(P);
	sumT.setZero();

	for(int v = 0; v < P; v++)
	{
		Eigen::VectorXd y = Y.col(v);
		const double delta = fit_delta_logspace(s, U, X, y);
		Eigen::VectorXd t(N);
		if(compute_transformed_phenotype(s, U, X, y, delta, t) != 0)
		{
			cerr << "Error computing transformed phenotype for column " << v << endl;
			return 1;
		}
		T.col(v) = t;
		sumT[v] = t.sum();
		cerr << "Phenotype[" << v << "] delta=" << delta << " sum(t)=" << sumT[v] << endl;
	}

	// matrix shards list
	vector<string> matrixFilenames = createFileList(options.outputFilename);
	if(matrixFilenames.empty())
	{
		cerr << "Error: matrix file list is empty." << endl;
		return 1;
	}

	return process(matrixFilenames, pheno_to_accession_map, T, sumT, P, (int)accession_names.size(), options);
}

