/*
 */

#include <iostream>
#include <stdlib.h>
#include <stdio.h>
#include <seqan/arg_parse.h>
#include <chrono>
#include <fstream>
#include <unistd.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <string>
#include <set>
#include <seqan/seq_io.h>
#include <vector>
#include <stdexcept>
#include <cstdint>
#include <algorithm>

using namespace seqan2;
using namespace std;
using namespace std::chrono;

struct ModifyStringOptions
{
    CharString paDatabasesFilenames; // matrix_list.txt
    int kmer_size;
    CharString geneFilename;
    CharString kmer_databases;       // unified_list.txt
    CharString indexFilename;        // optional: where to store/read index
    bool forceRebuildIndex{false};
};

seqan2::ArgumentParser::ParseResult parseCommandLine(ModifyStringOptions & options,
                                                    int argc, char const ** argv)
{
    ArgumentParser parser("kmat_gene_search2");

    addOption(parser, ArgParseOption("p", "pa-databases",
                                    "A file with a list of PA matrix stripe files (matrix_list.txt)",
                                    ArgParseArgument::STRING, "TEXT", true));
    setRequired(parser, "pa-databases");

    addOption(parser, ArgParseOption("k", "kmer-list",
                                    "A file with a list of all accession names in order (unified_list.txt)",
                                    ArgParseArgument::STRING, "TEXT", true));
    setRequired(parser, "kmer-list");

    addOption(parser, ArgParseOption("s", "kmer-size",
                                    "K-mer size (must match database k)",
                                    ArgParseArgument::INTEGER, "INT"));
    setRequired(parser, "kmer-size");

    addOption(parser, ArgParseOption("g", "gene-of-interest",
                                    "FASTA file containing your gene of interest.",
                                    ArgParseArgument::STRING, "TEXT", true));
    setRequired(parser, "gene-of-interest");

    addOption(parser, ArgParseOption("x", "index",
                                    "Optional index filename (default: <matrix_list.txt>.idx)",
                                    ArgParseArgument::STRING, "TEXT"));
    addOption(parser, ArgParseOption("r", "rebuild-index",
                                    "Force rebuild of the index even if it exists."));

    setShortDescription(parser, "kmat_gene_search2");
    setVersion(parser, "0.1.0");
    setDate(parser, "Mar 2026");

    ArgumentParser::ParseResult res = parse(parser, argc, argv);
    if (res != ArgumentParser::PARSE_OK) return res;

    getOptionValue(options.paDatabasesFilenames, parser, "pa-databases");
    getOptionValue(options.geneFilename,         parser, "gene-of-interest");
    getOptionValue(options.kmer_size,            parser, "kmer-size");
    getOptionValue(options.kmer_databases,       parser, "kmer-list");

    if (isSet(parser, "index"))
        getOptionValue(options.indexFilename, parser, "index");
    else {
        // default: matrix_list.txt.idx
        std::string def = std::string(toCString(options.paDatabasesFilenames)) + ".idx";
        options.indexFilename = def;
    }

    options.forceRebuildIndex = isSet(parser, "rebuild-index");
    return ArgumentParser::PARSE_OK;
}

// LSB-first 2-bit encoding (your original)
int encode(const Dna5String kmer, unsigned long long int& x_ull)
{
    x_ull = 0;
    for (size_t i = 0; i < length(kmer); ++i)
    {
        char nucleotide = kmer[i];
        switch (nucleotide)
        {
            case 'A': break;
            case 'G': x_ull |= (1ULL << (2*i + 1)); break;
            case 'C': x_ull |= (1ULL << (2*i));     break;
            case 'T':
                x_ull |= (1ULL << (2*i));
                x_ull |= (1ULL << (2*i + 1));
                break;
            default:
                return 1;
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

vector<CharString> createFileList(CharString listFile)
{
    vector<CharString> v;
    string line;
    ifstream file(toCString(listFile));
    if (file.is_open())
    {
        while (getline(file, line))
        {
            if (!line.empty())
                v.push_back(line);
        }
        file.close();
    }
    return v;
}

void kmers_from_gene(CharString filename, std::set<uint64_t> &kmers_to_search_for, int kmer_size)
{
    CharString id;
    Dna5String seq;
    SeqFileIn seqFileIn(toCString(filename));
    readRecord(id, seq, seqFileIn);

    // include last possible k-mer
    for (int i = 0; i <= (int)length(seq) - kmer_size; i++)
    {
        Dna5String inf = infix(seq, i, i + kmer_size);
        unsigned long long int encoded;
        encode(inf, encoded);
        kmers_to_search_for.insert((uint64_t)encoded);

        reverseComplement(inf);
        encode(inf, encoded);
        kmers_to_search_for.insert((uint64_t)encoded);
    }
    close(seqFileIn);
}

#pragma pack(push, 1)
struct PARec {
    uint64_t kmer_code;
    uint64_t word;
};
struct IndexRec {
    uint64_t kmer_code;
    uint64_t row_index;
};
#pragma pack(pop)

static constexpr std::streamoff REC_SIZE = 16;
static constexpr std::streamoff INDEX_REC_SIZE = 16;

static uint64_t get_file_size(std::ifstream &f)
{
    f.seekg(0, std::ios::end);
    std::streamoff sz = f.tellg();
    f.seekg(0, std::ios::beg);
    return (uint64_t)sz;
}

static uint64_t num_records_in_stripe(std::ifstream &f)
{
    uint64_t sz = get_file_size(f);
    if (sz % (uint64_t)REC_SIZE != 0)
        throw std::runtime_error("Stripe file size is not a multiple of 16 bytes");
    return sz / (uint64_t)REC_SIZE;
}

static bool file_exists(const std::string &path)
{
    struct stat st;
    return stat(path.c_str(), &st) == 0;
}

static void validate_stripes(std::vector<std::ifstream> &infiles,
                             const std::vector<CharString> &pa_matrix,
                             size_t num_accessions)
{
    size_t expected_stripes = (num_accessions + 63) / 64;
    if (infiles.size() != expected_stripes)
    {
        std::cerr << "ERROR: Number of stripe files (" << infiles.size()
                  << ") does not match expected ceil(N/64) = " << expected_stripes
                  << " for N=" << num_accessions << " accessions.\n";
        std::cerr << "Check matrix_list.txt and unified_list.txt.\n";
        exit(1);
    }

    uint64_t nrec0 = num_records_in_stripe(infiles[0]);
    uint64_t sz0   = get_file_size(infiles[0]);

    for (size_t i = 1; i < infiles.size(); i++)
    {
        uint64_t nreci = num_records_in_stripe(infiles[i]);
        uint64_t szi   = get_file_size(infiles[i]);

        if (nreci != nrec0 || szi != sz0)
        {
            std::cerr << "ERROR: Stripe file sizes/record counts differ.\n";
            std::cerr << "  " << toCString(pa_matrix[0]) << ": size=" << sz0 << " recs=" << nrec0 << "\n";
            std::cerr << "  " << toCString(pa_matrix[i]) << ": size=" << szi << " recs=" << nreci << "\n";
            exit(1);
        }
    }
}

static void build_index_file(const std::string &index_path,
                             std::ifstream &stripe0,
                             uint64_t num_rows)
{
    std::cerr << "[INFO] Building index: " << index_path << "\n";
    std::vector<IndexRec> idx;
    idx.reserve((size_t)num_rows);

    stripe0.seekg(0, std::ios::beg);
    for (uint64_t i = 0; i < num_rows; i++)
    {
        PARec r;
        if (!stripe0.read(reinterpret_cast<char*>(&r), sizeof(PARec)))
            throw std::runtime_error("Failed reading stripe0 while building index");
        idx.push_back(IndexRec{r.kmer_code, i});
    }

    std::sort(idx.begin(), idx.end(),
              [](const IndexRec &a, const IndexRec &b){ return a.kmer_code < b.kmer_code; });

    // write as flat binary array
    std::ofstream out(index_path, std::ios::binary | std::ios::trunc);
    if (!out.is_open())
        throw std::runtime_error("Failed to open index file for writing");

    out.write(reinterpret_cast<const char*>(idx.data()),
              (std::streamsize)(idx.size() * sizeof(IndexRec)));

    if (!out.good())
        throw std::runtime_error("Failed writing index file");

    out.close();
    std::cerr << "[INFO] Index built with " << idx.size() << " entries.\n";
}

static uint64_t index_num_records(std::ifstream &idxf)
{
    uint64_t sz = get_file_size(idxf);
    if (sz % (uint64_t)INDEX_REC_SIZE != 0)
        throw std::runtime_error("Index file size is not a multiple of 16 bytes");
    return sz / (uint64_t)INDEX_REC_SIZE;
}

static bool index_find_row(std::ifstream &idxf, uint64_t target_kmer, uint64_t &row_index_out)
{
    uint64_t n = index_num_records(idxf);

    uint64_t lo = 0, hi = n; // [lo, hi)
    while (lo < hi)
    {
        uint64_t mid = lo + (hi - lo) / 2;
        idxf.seekg((std::streamoff)mid * INDEX_REC_SIZE, std::ios::beg);

        IndexRec r;
        if (!idxf.read(reinterpret_cast<char*>(&r), sizeof(IndexRec)))
            throw std::runtime_error("Index read failed during binary search");

        if (r.kmer_code < target_kmer) lo = mid + 1;
        else hi = mid;
    }

    if (lo >= n) return false;

    idxf.seekg((std::streamoff)lo * INDEX_REC_SIZE, std::ios::beg);
    IndexRec r;
    if (!idxf.read(reinterpret_cast<char*>(&r), sizeof(IndexRec)))
        throw std::runtime_error("Index read failed at candidate");

    if (r.kmer_code != target_kmer) return false;

    row_index_out = r.row_index;
    return true;
}

static void fetch_words_at_row(std::vector<std::ifstream> &infiles,
                               uint64_t row_index,
                               uint64_t target_kmer,
                               std::vector<uint64_t> &words_out,
                               bool sanity_check = true)
{
    words_out.clear();
    words_out.reserve(infiles.size());

    for (auto &f : infiles)
    {
        f.seekg((std::streamoff)row_index * REC_SIZE, std::ios::beg);
        PARec r;
        if (!f.read(reinterpret_cast<char*>(&r), sizeof(PARec)))
            throw std::runtime_error("Read failed fetching PA row");

        if (sanity_check && r.kmer_code != target_kmer)
            throw std::runtime_error("Stripe files out of sync: kmer_code mismatch at row");

        words_out.push_back(r.word);
    }
}

// Print bits in unified_list order: accession a -> bit a (LSB-first) across stripe words
static void print_bits_accession_order(const std::vector<uint64_t> &words, size_t num_accessions)
{
    for (size_t a = 0; a < num_accessions; a++)
    {
        size_t w = a / 64;
        size_t b = a % 64;
        uint64_t bit = (words[w] >> b) & 1ULL;
        std::cout << bit;
    }
}

int readInPA_random_access_indexed(std::vector<CharString> &pa_matrix,
                                  int kmer_size,
                                  std::vector<CharString> &kmer_dbs,
                                  const std::set<uint64_t> &kmers_to_search_for,
                                  const std::string &index_path,
                                  bool force_rebuild_index)
{
    // Open stripes
    std::vector<std::ifstream> infiles;
    infiles.reserve(pa_matrix.size());

    for (const auto &filename : pa_matrix)
    {
        infiles.emplace_back(toCString(filename), std::ios::binary);
        if (!infiles.back().is_open())
        {
            std::cerr << "Failed to open file: " << filename << "\n";
            return 1;
        }
    }

    validate_stripes(infiles, pa_matrix, (size_t)length(kmer_dbs));

    // Ensure index exists (or build it)
    uint64_t num_rows = num_records_in_stripe(infiles[0]);
    if (force_rebuild_index || !file_exists(index_path))
    {
        build_index_file(index_path, infiles[0], num_rows);
    }

    // Open index
    std::ifstream idxf(index_path, std::ios::binary);
    if (!idxf.is_open())
        throw std::runtime_error("Failed to open index file for reading");

    // Query loop
    std::vector<uint64_t> words;

    for (const auto &kcode : kmers_to_search_for)
    {
        uint64_t row_index = 0;
        bool found = index_find_row(idxf, (uint64_t)kcode, row_index);

        std::string kmer_str;
        decode(kcode, kmer_str, (uint32_t)kmer_size);

        if (!found)
        {
            words.assign(((size_t)length(kmer_dbs) + 63) / 64, 0ULL);
        }
        else
        {
            fetch_words_at_row(infiles, row_index, (uint64_t)kcode, words, /*sanity_check=*/true);
        }

        std::cout << kmer_str << "\t";
        print_bits_accession_order(words, (size_t)length(kmer_dbs));
        std::cout << "\n";
    }

    idxf.close();
    for (auto &f : infiles) f.close();
    return 0;
}

// Usage:
//   ./kmat_gene_search2 -p matrix_list.txt -s 31 -g gene.fa -k unified_list.txt
// Optional:
//   -x matrix.idx
//   -r  (rebuild index)
int main(int argc, char const ** argv)
{
    ModifyStringOptions options;
    ArgumentParser::ParseResult res = parseCommandLine(options, argc, argv);
    if (res != ArgumentParser::PARSE_OK)
        return res == ArgumentParser::PARSE_ERROR;

    vector<CharString> kmer_dbs  = createFileList(options.kmer_databases);
    vector<CharString> pa_matrix = createFileList(options.paDatabasesFilenames);

    std::set<uint64_t> kmers_to_search_for;
    kmers_from_gene(options.geneFilename, kmers_to_search_for, options.kmer_size);

    return readInPA_random_access_indexed(pa_matrix,
                                         options.kmer_size,
                                         kmer_dbs,
                                         kmers_to_search_for,
                                         std::string(toCString(options.indexFilename)),
                                         options.forceRebuildIndex);
}
