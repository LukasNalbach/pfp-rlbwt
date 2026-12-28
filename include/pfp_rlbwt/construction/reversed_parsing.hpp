/**
 * part of LukasNalbach/pfp-rlbwt
 *
 * MIT License
 *
 * Copyright (c) Lukas Nalbach
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

/**
 * @file reversed_parsing.hpp
 * @brief writes the prefix-free parsing of the reversed text, which is computed from the parsing of the text, to a file
 *        and reads it
 */

#ifndef PFP_RLBWT_PFP_RLBWT_CONSTRUCTION_REVERSED_PARSING_HPP
#define PFP_RLBWT_PFP_RLBWT_CONSTRUCTION_REVERSED_PARSING_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <omp.h>

#include <misc/bits.hpp>
#include <misc/files.hpp>
#include <misc/memory.hpp>
#include <misc/sort.hpp>
#include <misc/threads.hpp>
#include <pfp_rlbwt/construction/common.hpp>
#include <pfp_rlbwt/construction/parse.hpp>

namespace pfp_rlbwt {

/* The prefix-free parsing of T^R follows from that of T if the trigger strings of T are chosen by symmetric_window_hash:
   the phrases of T^R are the reversed phrases of T, in the reverse order. Only the dollars change: with the first phrase
   $ x and the last phrase y $^w of T, the first phrase of T^R is $ y^R and the last one is x^R $^w (if T has only one
   phrase $ T $^w, that of T^R is $ T^R $^w). The file stores the parsing of T^R as the struct parsing: its sizes and
   the phrase runs of its parts (see reversed_parsing_fields), and then the arrays of the dictionary and the phrase runs
   of each part (see reversed_parsing_layout). Part u of T^R consists of the reversed phrase runs of part p-1-u of T. */

// the sizes of a part of the phrase runs (see thread_phrases)
struct reversed_part_fields {
    uint64_t num_runs = 0; // the number of phrase runs
    uint64_t length = 0; // the total length of the phrase runs
    uint64_t last_copies = 0; // the number of phrases of the last phrase run
    uint64_t continues = 0; // 1 <=> the last phrase run continues in the next part with phrase runs (see parsing)
    // the number of word ids stored with word_id_vector::long_bytes bytes; they precede the other ones, which are stored
    // with word_id_vector::short_bytes bytes
    uint64_t num_long_ids = 0;
    uint64_t copies_bytes = 0; // the number of bytes of the numbers of phrases (see thread_phrases::copies)
};

// the sizes at the beginning of the file, followed by the fields of the parts (see reversed_part_fields)
struct reversed_parsing_fields {
    uint64_t n = 0, w = 0, num_phrases = 0, num_phrase_runs = 0, max_symbol = 0, position_bytes = 0; // see parsing
    uint64_t num_words = 0; // the number of words
    uint64_t dictionary_size = 0; // the total length of the words and their separators
    uint64_t num_repeated_words = 0; // the number of words with a phrase run of at least two phrases
    uint64_t num_parts = 0; // the number of parts of the phrase runs
};

// the offsets of the arrays in the file in bytes
struct reversed_parsing_layout {
    uint8_t start_bytes; // bytes per value of word_start
    uint8_t occ_bytes; // bytes per value of num_occ
    uint64_t parts; // the fields of the parts
    uint64_t repeated_words; // the ranks of the words with a phrase run of at least two phrases, 8 bytes each
    uint64_t word_start, num_occ, text; // the arrays of the dictionary (see dictionary)
    uint64_t word_rank; // the ranks of the words, 4 bytes each (see parsing::word_rank)
    // [0..num_parts-1] the word ids, the bits of the phrase runs (see thread_phrases::multi_runs) and the numbers of
    // phrases (see thread_phrases::copies) of each part
    std::vector<uint64_t> ids, multi_runs, copies;

    reversed_parsing_layout(const reversed_parsing_fields& fields, const std::vector<reversed_part_fields>& part_fields,
        uint64_t symbol_bytes);
};

/**
 * @brief returns whether the reversed string a[0..a_len-1] is lexicographically smaller than the reversed string
 *        b[0..b_len-1]
 */
template <typename sym_t>
inline bool reversed_less(const sym_t* a, uint64_t a_len, const sym_t* b, uint64_t b_len);

/**
 * @brief writes the parsing of T^R to a file
 * @param prs the parsing of T (not changed); its trigger strings have been chosen by symmetric_window_hash
 * @param path path of the file (removed if an exception is thrown)
 * @param threads number of threads
 */
template <typename sym_t>
void store_reversed_parsing(const parsing<sym_t>& prs, const std::string& path, uint16_t threads);

/**
 * @brief reads a parsing that store_reversed_parsing has written
 * @param path path of the file
 * @param threads number of threads
 */
template <typename sym_t>
parsing<sym_t> load_reversed_parsing(const std::string& path, uint16_t threads);

} // namespace pfp_rlbwt

#include <pfp_rlbwt/construction/reversed_parsing.tpp>

#endif // PFP_RLBWT_PFP_RLBWT_CONSTRUCTION_REVERSED_PARSING_HPP
