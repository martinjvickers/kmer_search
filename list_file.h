#ifndef KMER_SEARCH_LIST_FILE_H
#define KMER_SEARCH_LIST_FILE_H

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

// One entry per line: skip blank/comment lines and ignore trailing fields.
// Keep order and duplicates because accession positions define matrix bits.
template <typename Entry>
std::vector<Entry> readListFile(const char *filename)
{
    std::vector<Entry> entries;
    std::ifstream file(filename);
    std::string line;
    while (std::getline(file, line))
    {
        std::istringstream fields(line);
        std::string entry;
        if (fields >> entry && entry[0] != '#')
            entries.push_back(entry);
    }
    return entries;
}

#endif
