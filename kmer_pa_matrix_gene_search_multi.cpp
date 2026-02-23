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
#include <seqan/seq_io.h>

using namespace seqan2;
using namespace std;
using namespace std::chrono;

struct ModifyStringOptions 
{
	CharString paDatabasesFilenames;
	int kmer_size;
	CharString geneFilename;
	CharString kmer_databases;
};

struct kmer
{
	uint64 k;
	vector<uint64> bits;
};

seqan2::ArgumentParser::ParseResult parseCommandLine(ModifyStringOptions & options, 
                                                    int argc, char const ** argv) {
  ArgumentParser parser("kmer_pa_matrix");
  addOption(parser, ArgParseOption("p", "pa-databases",
			           "A file with a list of pa matrices",
                                    ArgParseArgument::STRING, "TEXT", true));
  setRequired(parser, "pa-databases");

  addOption(parser, ArgParseOption("k", "kmer-list",
				   "A file with a list of all accession names in order",
				   ArgParseArgument::STRING, "TEXT", true));
  setRequired(parser, "kmer-list");

  addOption(parser, ArgParseOption("s", "kmer-size",
	                           "At the moment we specify the kmer size, this should match the kmer size of the database",
	                            ArgParseArgument::INTEGER, "INT"));
  setRequired(parser, "kmer-size");

  addOption(parser, ArgParseOption("g", "gene-of-interest",
                                   "This is a fasta file of your gene.",
                                   ArgParseArgument::STRING, "TEXT", true));

  setRequired(parser, "gene-of-interest");

  setShortDescription(parser, "kmer_pa_matrix");
  setVersion(parser, "0.0.1");
  setDate(parser, "Feb 2026");
  addUsageLine(parser, "-k kmerdb -i pa_matrix.bin \
                        [\\fIOPTIONS\\fP] ");
  addDescription(parser, "");
  ArgumentParser::ParseResult res = parse(parser, argc, argv);

  if (res != ArgumentParser::PARSE_OK){
    return res;
  }

  getOptionValue(options.paDatabasesFilenames, parser, "pa-databases");
  getOptionValue(options.geneFilename, parser, "gene-of-interest");
  getOptionValue(options.kmer_size, parser, "kmer-size");
  getOptionValue(options.kmer_databases, parser, "kmer-list");

  return ArgumentParser::PARSE_OK;
}

int encode(const Dna5String kmer, unsigned long long int& x_ull)
{
	x_ull = 0;
	for (size_t i = 0; i < length(kmer); ++i)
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

uint64_t reverseBits(uint64_t n)
{
	bitset<64> bits(n);
	string s = bits.to_string();
	std::reverse(s.begin(), s.end());
	return bitset<64>(s).to_ulong();
}

int readInPA(vector<CharString> &pa_matrix, int kmer_size, vector<CharString> &kmer_dbs, std::set<uint64> kmers_to_search_for)
{
	std::vector<std::ifstream> infiles;
	for (const auto &filename : pa_matrix)
        {
		infiles.emplace_back(toCString(filename), std::ios::binary);
		if (!infiles.back().is_open())
		{
			std::cerr << "Failed to open file: " << filename << std::endl;
			return 1;
		}


		cout << "opened " << filename << endl;
	}

	size_t numUint64 = (length(kmer_dbs) + 63) / 64; // number of uints used
	int bits_at_the_end = 64 - ((numUint64 * 64) - length(kmer_dbs));
	uint64 counter = 0;


	while(true)
	{
		bool printed = false;
		for(int i = 0; i < infiles.size(); i++)
		{
			kmer matrix;
	                uint64 byte;
			if (!infiles[i].read(reinterpret_cast<char*>(&matrix.k), sizeof(matrix.k))) break;
			if (!infiles[i].read(reinterpret_cast<char*>(&byte), sizeof(uint64))) break;

			// check to see if the kmer is in our fasta file
			if(kmers_to_search_for.count(matrix.k))
			{
				string kmer;
	                        decode(matrix.k, kmer, kmer_size);
				uint64 rev = reverseBits(byte);
				std::bitset<64> x(rev);

				if(printed == false)
				{
					cout << kmer << "\t";
					printed = true;
				}

				if(i < numUint64-1)
				{
					cout << x;
				}
				else if(i == numUint64-1)
				{
					for(int j = 0; j < bits_at_the_end; j++)
					{
						std::bitset<64> t(byte);
						cout << t[j];
					}
				}

				if(i == infiles.size()-1)
				{
					cout << endl;
				}				
			}
		}
	}

	for(int i = 0; i < pa_matrix.size(); i++)
	{
		infiles[i].close();
	}

	return 0;
}

void kmers_from_gene(CharString filename, std::set<uint64> &kmers_to_search_for, int kmer_size)
{
	CharString id;
	Dna5String seq;
	SeqFileIn seqFileIn(toCString(filename));
	readRecord(id, seq, seqFileIn);

	for(int i = 0; i < length(seq)-kmer_size-1; i++)
	{
		Dna5String inf = infix(seq, i, i+kmer_size);
		unsigned long long int encoded;
		encode(inf, encoded);
		kmers_to_search_for.insert(encoded);
		reverseComplement(inf);
		encode(inf, encoded);
		kmers_to_search_for.insert(encoded);
	}
	close(seqFileIn);

}

// A basic template to get up and running quickly
// ./kmer_pa_matrix_search -k examples/massive_list.txt -i meh.out -l kmer.txt -s 3
//
// ./kmat_fasta -s 31 -p matrix_list.txt -f genes.fa
int main(int argc, char const ** argv)
{
	//parse our options
	ModifyStringOptions options;
	ArgumentParser::ParseResult res = parseCommandLine(options,argc, argv);
	if(res != ArgumentParser::PARSE_OK){
		return res == ArgumentParser::PARSE_ERROR;
	}

	// get kmer databases from file
	vector<CharString> kmer_dbs = createFileList(options.kmer_databases);
	vector<CharString> pa_matrix = createFileList(options.paDatabasesFilenames);

	std::set<uint64> kmers_to_search_for;
	kmers_from_gene(options.geneFilename, kmers_to_search_for, options.kmer_size);

	// begin cycling through the PA matrix, looking for the kmers
	//readInPA(pa_matrix, options.outputFilename, kmer_dbs, options.kmer_size);
	readInPA(pa_matrix, options.kmer_size, kmer_dbs, kmers_to_search_for);

	return 0;

}
