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
 * @file test-pfp-rlbwt.cpp
 * @brief fuzz tests of pfp_rlbwt::build and pfp_rlbwt::build_reversed
 */

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>
#include <omp.h>

#include <misc/cli_help.hpp>
#include <misc/repetitive_input.hpp>
#include <misc/temp_files.hpp>
#include <pfp_rlbwt/construction/parse.hpp>
#include <pfp_rlbwt/fasta.hpp>
#include <pfp_rlbwt/pfp_rlbwt.hpp>
#include <rlbwt/byte_file.hpp>
#include <rlbwt/readers.hpp>
#include "test-compressed-input.hpp"
#include "test-fasta.hpp"
#include "test-fuzz.hpp"
#include "test-inputs.hpp"
#include "test-references.hpp"

namespace {

// initial maximum length of a fuzzed text; length of the text of the file_source test
constexpr uint64_t max_text_length = 20000;
// maximum length of a fuzzed text, adjusted by run_fuzz
uint64_t text_length = max_text_length;

// maximum size of a small alphabet (see random_text), window length, modulus and number of threads of a fuzzed
// construction
constexpr uint64_t max_sigma = 6;
constexpr uint64_t max_window = 8;
constexpr uint64_t max_modulus = 24;
constexpr uint64_t max_threads = 8;

// largest recursion_min_phrase_runs of a fuzzed recursive construction
constexpr uint64_t max_recursion_min_runs = 64;

// maximum number of extra sections of the runs file and maximum number of bytes of one
constexpr uint64_t max_extra_sections = 3;
constexpr uint64_t max_extra_section_bytes = 100;

// largest number of runs per block of a fuzzed construction (a multiple of 8) and number of random accesses per reader
constexpr uint64_t max_runs_per_block = 64;
constexpr uint64_t random_accesses = 16;
// largest number of LCP values per LCP block of a fuzzed construction
constexpr uint64_t max_lcp_values_per_block = 2 * max_runs_per_block;

/* length of the random text of the test lcp_blocks_across_batches: the compressed writer reads the records of about
   stream_bytes bytes per batch, so the runs of the text fill several batches */
constexpr uint64_t batches_text_length = pfp_rlbwt::direct_block_reader::stream_bytes;

// the bytes of a random FASTA file, the separators its transformation uses and the largest sample period of its scan
const std::string fasta_bytes = ">>\n\n\n\r\rACGTNacgtx \t";
const std::string fasta_separators = "#\n";
constexpr uint64_t max_sample_period = 64;

// the number of random ranges read from the text of a FASTA file
constexpr uint64_t fasta_random_reads = 8;

// the largest number of symbols a reader of the ranges of a FASTA file is asked for at once
constexpr uint64_t max_fasta_block = 64;

/* the bytes of the lines of a FASTA file with long lines: header lines and sequence lines of up to
   max_long_line_windows windows of a direct_reader, so that ranges start more than a window after the start of their
   line (see fasta_range_start) */
const std::string fasta_long_line_bytes = "ACGTNacgtx\r \t";
constexpr uint64_t max_long_lines = 4;
constexpr uint64_t max_long_line_windows = 3;

thread_local std::mt19937_64 gen(test_seed() + omp_get_thread_num());

// returns a random integer in [lo..hi]
uint64_t random_in(uint64_t lo, uint64_t hi) { return std::uniform_int_distribution<uint64_t>(lo, hi)(gen); }

// the expected output for a text T
struct reference_t {
    // [0..n-1] the BWT, the suffix array and the LCP array of T$ (n = |T$|)
    std::vector<uint64_t> bwt, sa, lcp_full;
    /* [0..r-1] for run i: its start, its symbol, its length, the SA values at its start and at its end and the LCP
       value at its start (0 for run 0) */
    std::vector<uint64_t> start, sym, len, ssa, esa, lcp;
};

// removes files when it goes out of scope
struct file_remover {
    std::vector<std::string> paths;

    ~file_remover()
    {
        std::error_code ec;
        for (const std::string& path : paths) std::filesystem::remove(path, ec);
    }
};

// returns the paths of all output files of pfp_rlbwt::build with a prefix
std::vector<std::string> output_files(const std::string& prefix)
{
    std::vector<std::string> paths;

    for (const char* ext : { pfp_rlbwt::ext_runs, pfp_rlbwt::ext_bwt, pfp_rlbwt::ext_sa, pfp_rlbwt::ext_lcp }) {
        paths.push_back(prefix + ext);
    }

    return paths;
}

// computes the expected output for a text T from the suffix array of T$
template <typename sym_t>
reference_t compute_reference(const std::vector<sym_t>& text)
{
    const uint64_t n = text.size() + 1;
    // T as integers; the terminator $ is smaller than every symbol (pfp_rlbwt::min_symbol > pfp_rlbwt::terminator)
    const std::vector<uint64_t> values(text.begin(), text.end());
    const std::vector<int64_t> SA = compute_reference_sa<uint64_t>(values, n - 1, omp_get_max_threads());
    // returns T$[i]
    auto at = [&](uint64_t i) -> uint64_t { return i + 1 == n ? pfp_rlbwt::terminator : values[i]; };

    // [0..n-1] the LCP array of T$
    const std::vector<uint64_t> LCP = compute_reference_lcp(values, SA);

    reference_t expected;

    for (uint64_t i = 0; i < n; i++) {
        const uint64_t c = SA[i] == 0 ? pfp_rlbwt::terminator : at(SA[i] - 1);
        expected.bwt.push_back(c);
        expected.sa.push_back(SA[i]);
        expected.lcp_full.push_back(LCP[i]);

        if (i == 0 || c != expected.sym.back()) {
            if (i != 0) expected.esa.push_back(SA[i - 1]);
            expected.start.push_back(i);
            expected.sym.push_back(c);
            expected.len.push_back(0);
            expected.ssa.push_back(SA[i]);
            expected.lcp.push_back(i == 0 ? 0 : LCP[i]);
        }

        expected.len.back()++;
    }

    expected.esa.push_back(SA[n - 1]);
    return expected;
}

// reads the bytes of a file
std::vector<uint8_t> read_bytes(const std::string& file)
{
    std::ifstream in(file, std::ios::binary);
    return std::vector<uint8_t>(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

// returns the number of reads of the file of a reader on the disk (0 for a representation in RAM)
template <typename reader_t>
uint64_t reads_of(const reader_t& reader)
{
    if constexpr (requires { reader.num_reads(); }) return reader.num_reads();
    else return 0;
}

// checks a run read from a runs file against run i of the expected output
void check_run(const pfp_rlbwt::run_record& rec, const reference_t& expected, uint64_t i, bool sa, bool lcp)
{
    ASSERT_EQ(rec.start, expected.start[i]) << "run " << i;
    ASSERT_EQ(rec.length, expected.len[i]) << "run " << i;
    ASSERT_EQ(rec.symbol, expected.sym[i]) << "run " << i;
    ASSERT_EQ(rec.sa_start, sa ? expected.ssa[i] : 0) << "run " << i;
    ASSERT_EQ(rec.sa_end, sa ? expected.esa[i] : 0) << "run " << i;
    ASSERT_EQ(rec.lcp, lcp ? expected.lcp[i] : 0) << "run " << i;
}

/* checks the random access of a reader on the disk or in RAM against the expected output: record for every run (in RAM)
   or for random runs (on the disk), the other accesses for random runs and BWT positions; on the disk, record reads the
   file record_reads times and each other access once */
template <typename reader_t>
void check_random_access(reader_t& reader, const reference_t& expected, uint64_t record_reads, bool sa, bool lcp)
{
    const uint64_t r = expected.sym.size(), n = expected.bwt.size();
    ASSERT_EQ(reader.num_runs(), r);
    ASSERT_EQ(reader.text_length(), n);

    constexpr bool on_disk = requires { reader.num_reads(); };

    // returns the result of access, after checking that it has read the file reads times (on the disk)
    auto counted = [&](uint64_t reads, auto access) {
        const uint64_t before = reads_of(reader);
        const auto value = access();
        if constexpr (on_disk) EXPECT_EQ(reads_of(reader) - before, reads);
        return value;
    };

    for (uint64_t k = 0; k < (on_disk ? random_accesses : r); k++) {
        const uint64_t i = on_disk ? random_in(0, r - 1) : k;
        ASSERT_NO_FATAL_FAILURE(check_run(counted(record_reads, [&] { return reader.record(i); }), expected, i, sa,
            lcp));
    }

    for (uint64_t k = 0; k < random_accesses; k++) {
        const uint64_t i = random_in(0, r - 1);
        const pfp_rlbwt::run_head head = counted(1, [&] { return reader.run(i); });
        ASSERT_EQ(head.start, expected.start[i]) << "run " << i;
        ASSERT_EQ(head.symbol, expected.sym[i]) << "run " << i;
        ASSERT_EQ(counted(1, [&] { return reader.length(i); }), expected.len[i]) << "run " << i;

        if (sa) {
            ASSERT_EQ(counted(1, [&] { return reader.sa_start(i); }), expected.ssa[i]) << "run " << i;
            ASSERT_EQ(counted(1, [&] { return reader.sa_end(i); }), expected.esa[i]) << "run " << i;
        }

        if (lcp) ASSERT_EQ(counted(1, [&] { return reader.lcp(i); }), expected.lcp[i]) << "run " << i;
        const uint64_t j = random_in(0, n - 1);
        const uint64_t run = std::upper_bound(expected.start.begin(), expected.start.end(), j) - expected.start.begin() - 1;
        ASSERT_EQ(counted(1, [&] { return reader.run_of(j); }), run) << "position " << j;
    }
}

// compares the output of a build with the given parameters for a text, written with a prefix, with the expected output
template <typename sym_t>
void check_output(const std::string& prefix, const std::vector<sym_t>& text, const pfp_rlbwt::params& params,
    const pfp_rlbwt::result& result)
{
    const reference_t expected = compute_reference(text);
    const uint64_t n = text.size() + 1;
    const uint64_t r = expected.sym.size();
    const bool sa = params.write_sa_samples, lcp = params.write_lcp_samples;
    const bool plain = params.format == pfp_rlbwt::file_format::plain;
    const uint8_t position_bytes = byte_width(n);
    EXPECT_EQ(result.n_with_terminator, n);
    ASSERT_EQ(result.r, r);

    // the runs file contains exactly the sections of its format, and the temporary files are removed
    const std::string runs = prefix + pfp_rlbwt::ext_runs;
    pfp_rlbwt::run_data_file file;
    ASSERT_TRUE(file.open(runs));
    ASSERT_EQ(file.format(), params.format);
    std::vector<uint64_t> ids = plain
        ? std::vector<uint64_t> { pfp_rlbwt::section_fields, pfp_rlbwt::section_records, pfp_rlbwt::section_record_samples }
        : std::vector<uint64_t> { pfp_rlbwt::section_fields, pfp_rlbwt::section_run_blocks,
            pfp_rlbwt::section_run_block_index, pfp_rlbwt::section_symbol_code };

    if (!plain && sa) ids.insert(ids.end(), { pfp_rlbwt::section_sa_run_starts, pfp_rlbwt::section_sa_run_ends });
    if (!plain && lcp) ids.insert(ids.end(), { pfp_rlbwt::section_lcp_blocks, pfp_rlbwt::section_lcp_block_index });
    for (uint64_t id : ids) EXPECT_TRUE(file.contains(id)) << id;
    EXPECT_EQ(file.sections().size(), ids.size() + params.extra_sections.size());
    EXPECT_FALSE(std::filesystem::exists(runs + pfp_rlbwt::ext_temporary_records));
    EXPECT_FALSE(std::filesystem::exists(runs + "." + std::to_string(pfp_rlbwt::section_lcp_blocks)));
    // the temporary files of the first three levels (see build_level)
    for (const std::string& level : { std::string(), std::string("_2"), std::string("_2_3") }) {
        for (const char* ext : { pfp_rlbwt::ext_dictionary_sa, pfp_rlbwt::ext_phrase_run_ends,
                 pfp_rlbwt::ext_parse_isa }) {
            EXPECT_FALSE(std::filesystem::exists(prefix + level + ext)) << level << ext;
        }
    }

    // the sections are stored one after another, followed by the table of contents
    uint64_t end = 0;

    for (const pfp_rlbwt::run_data_entry& e : file.sections()) {
        EXPECT_EQ(e.offset, end) << e.id;
        end = e.offset + e.size;
    }

    EXPECT_EQ(end + file.sections().size() * sizeof(pfp_rlbwt::run_data_entry) + sizeof(uint64_t),
        std::filesystem::file_size(runs));
    const std::vector<uint8_t> bytes = read_bytes(runs);

    // the extra sections
    for (const pfp_rlbwt::extra_section& extra : params.extra_sections) {
        std::ostringstream extra_bytes;
        extra.write(extra_bytes);
        const pfp_rlbwt::run_data_entry* e = file.find(extra.id);
        ASSERT_NE(e, nullptr) << extra.id;
        EXPECT_EQ(std::string(bytes.begin() + e->offset, bytes.begin() + e->offset + e->size), extra_bytes.str())
            << extra.id;
    }

    // the fields
    const pfp_rlbwt::run_data_fields& f = file.fields();
    EXPECT_EQ(f.n, n);
    EXPECT_EQ(f.r, r);
    EXPECT_EQ(f.max_symbol, *std::max_element(expected.sym.begin(), expected.sym.end()));
    EXPECT_EQ(f.max_run_length, *std::max_element(expected.len.begin(), expected.len.end()));
    EXPECT_EQ(f.sa_samples, sa);
    EXPECT_EQ(f.lcp_samples, lcp);
    EXPECT_EQ(f.position_bytes, position_bytes);
    EXPECT_EQ(f.symbol_bytes, sizeof(sym_t));
    EXPECT_EQ(f.lcp_values_per_block, plain ? 0 : params.lcp_values_per_block);
    EXPECT_EQ(file.num_lcp_blocks(), plain || !lcp ? 0 : div_ceil(r, params.lcp_values_per_block));

    // the plain format: the records with byte widths, read directly from the file
    if (plain) {
        const pfp_rlbwt::record_layout layout(f);
        const uint64_t records = file.section(pfp_rlbwt::section_records).offset;
        EXPECT_EQ(layout.bytes, position_bytes * (1 + 2 * sa + lcp) + sizeof(sym_t));

        for (uint64_t i = 0; i < r; i++) {
            const uint8_t* rec = bytes.data() + records + i * layout.bytes;
            ASSERT_EQ(pfp_rlbwt::read_bytes(rec, position_bytes), expected.start[i]) << "run " << i;
            ASSERT_EQ(pfp_rlbwt::read_bytes(rec + position_bytes, sizeof(sym_t)), expected.sym[i]) << "run " << i;
            const uint8_t* values = rec + position_bytes + sizeof(sym_t);

            if (sa) {
                ASSERT_EQ(pfp_rlbwt::read_bytes(values, position_bytes), expected.ssa[i]) << "run " << i;
                ASSERT_EQ(pfp_rlbwt::read_bytes(values + position_bytes, position_bytes), expected.esa[i]) << "run " << i;
            }

            if (lcp) ASSERT_EQ(pfp_rlbwt::read_bytes(values + 2 * sa * position_bytes, position_bytes), expected.lcp[i]);
        }
    }

    // the streams: all runs, and a random range
    for (bool whole : { true, false }) {
        const uint64_t first = whole ? 0 : random_in(0, r - 1);
        const uint64_t last = whole ? r : random_in(first, r);
        pfp_rlbwt::run_stream stream(file, first, last);
        pfp_rlbwt::run_record rec;

        for (uint64_t i = first; i < last; i++) {
            ASSERT_FALSE(stream.done());
            stream.next(rec);
            ASSERT_NO_FATAL_FAILURE(check_run(rec, expected, i, sa, lcp));
        }

        ASSERT_TRUE(stream.done());
    }

    // the readers on the disk and in RAM
    if (plain) {
        pfp_rlbwt::plain_disk_reader reader(file);
        ASSERT_NO_FATAL_FAILURE(check_random_access(reader, expected, 1, sa, lcp));
    } else {
        pfp_rlbwt::compressed_disk_reader reader(file);
        ASSERT_NO_FATAL_FAILURE(check_random_access(reader, expected, 1 + 2 * sa + lcp, sa, lcp));
        pfp_rlbwt::compressed_ram_reader in_ram(file, random_in(1, max_threads));
        ASSERT_NO_FATAL_FAILURE(check_random_access(in_ram, expected, 0, sa, lcp));
    }

    pfp_rlbwt::packed_ram_reader packed(file, random_in(1, max_threads));
    ASSERT_NO_FATAL_FAILURE(check_random_access(packed, expected, 0, sa, lcp));

    // the full BWT
    if (params.write_bwt) {
        const std::vector<uint8_t> full = read_bytes(prefix + pfp_rlbwt::ext_bwt);
        ASSERT_EQ(full.size(), n * sizeof(sym_t));

        for (uint64_t i = 0; i < n; i++) {
            sym_t c;
            std::memcpy(&c, full.data() + i * sizeof(sym_t), sizeof(sym_t));
            ASSERT_EQ(uint64_t(c), expected.bwt[i]) << "BWT[" << i << "]";
        }
    }

    // checks the full SA or LCP array in the file with extension ext (position_bytes bytes per value)
    auto check_full = [&](const char* ext, const std::vector<uint64_t>& expected_values) {
        const std::vector<uint8_t> full = read_bytes(prefix + ext);
        ASSERT_EQ(full.size(), n * position_bytes) << ext;

        for (uint64_t i = 0; i < n; i++) {
            ASSERT_EQ(pfp_rlbwt::read_bytes(full.data() + i * position_bytes, position_bytes), expected_values[i])
                << ext << " " << i;
        }
    };

    if (params.write_sa) ASSERT_NO_FATAL_FAILURE(check_full(pfp_rlbwt::ext_sa, expected.sa));
    if (params.write_lcp) ASSERT_NO_FATAL_FAILURE(check_full(pfp_rlbwt::ext_lcp, expected.lcp_full));
}

// draws the parameters of a construction
pfp_rlbwt::params random_params()
{
    pfp_rlbwt::params params;
    params.window = random_in(1, max_window);
    params.modulus = random_in(1, max_modulus);
    // one thread in a parallel functionality (run_fuzz runs it on all threads)
    params.num_threads = omp_in_parallel() ? 1 : random_in(1, max_threads);
    // the values at the run boundaries and the full arrays are written with probability 1/2 each
    params.write_sa_samples = random_in(0, 1) != 0;
    params.write_lcp_samples = random_in(0, 1) != 0;
    params.write_bwt = random_in(0, 1) != 0;
    params.write_sa = random_in(0, 1) != 0;
    params.write_lcp = random_in(0, 1) != 0;
    params.format = random_in(0, 1) == 0 ? pfp_rlbwt::file_format::plain : pfp_rlbwt::file_format::compressed;
    // the block sizes: multiples of 8 runs up to max_runs_per_block runs, or the defaults
    if (random_in(0, 1) == 0) {
        params.runs_per_block = pfp_rlbwt::byte_bits * random_in(1, max_runs_per_block / pfp_rlbwt::byte_bits);
        params.runs_per_symbol_sample = random_in(1, params.runs_per_block);
    }

    // the LCP block size independently of the block size: 1, up to max_lcp_values_per_block values, or the default
    const uint64_t lcp_choice = random_in(0, 2);
    if (lcp_choice == 0) params.lcp_values_per_block = 1;
    else if (lcp_choice == 1) params.lcp_values_per_block = random_in(1, max_lcp_values_per_block);

    // the parse is suffix-sorted recursively with probability 1/2, then also parses with few phrase runs
    params.recursive = random_in(0, 1) == 0;

    if (params.recursive) {
        params.recursion_window = random_in(1, max_window);
        params.recursion_modulus = random_in(1, max_modulus);
        params.recursion_min_phrase_runs = random_in(0, max_recursion_min_runs);
    }

    // 0 (the smallest number of bytes) or any width in [min_value_bytes..max_value_bytes]
    params.position_bytes = random_in(0, 1) == 0 ? 0 : random_in(pfp_rlbwt::min_value_bytes, pfp_rlbwt::max_value_bytes);

    // the prefix-free parsing of the reversed text is written with probability 1/2 (see verify_reversed)
    if (random_in(0, 1) == 0) params.reversed_parsing_file = temporary_file_path("pfp-rlbwt-test-parsing-");

    // up to max_extra_sections extra sections with distinct identifiers and random bytes
    for (uint64_t i = random_in(0, max_extra_sections); i > 0; i--) {
        const uint64_t id = pfp_rlbwt::first_extra_section + params.extra_sections.size() + random_in(0, 1);
        if (!params.extra_sections.empty() && params.extra_sections.back().id >= id) continue;
        std::string bytes(random_in(0, max_extra_section_bytes), 0);
        for (char& c : bytes) c = char(random_in(0, UINT8_MAX));
        params.extra_sections.push_back({ id, [bytes](std::ostream& out) { out << bytes; } });
    }

    return params;
}

/* builds the output for the reversed text from the parsing that build has written for the text with the given parameters,
   with other random parameters of the output, and compares it with the expected output */
template <typename sym_t>
void verify_reversed(const std::vector<sym_t>& text, const pfp_rlbwt::params& params)
{
    ASSERT_TRUE(std::filesystem::exists(params.reversed_parsing_file));
    const pfp_rlbwt::params reversed_params = random_params();
    const std::string prefix = temporary_file_path("pfp-rlbwt-test-");
    const file_remover remover { output_files(prefix) };
    const pfp_rlbwt::result result = pfp_rlbwt::build_reversed<sym_t>(params.reversed_parsing_file, prefix, reversed_params);
    EXPECT_FALSE(std::filesystem::exists(params.reversed_parsing_file));
    const std::vector<sym_t> reversed(text.rbegin(), text.rend());
    ASSERT_NO_FATAL_FAILURE(check_output(prefix, reversed, reversed_params, result));
}

// builds the output for a text with the given parameters and compares it with the expected output
template <typename sym_t>
void verify_build(const std::vector<sym_t>& text, const pfp_rlbwt::params& params)
{
    const std::string prefix = temporary_file_path("pfp-rlbwt-test-");
    const file_remover remover { output_files(prefix) };
    pfp_rlbwt::memory_source<sym_t> source(text.data(), text.size());
    const pfp_rlbwt::result result = pfp_rlbwt::build(source, prefix, params);
    ASSERT_NO_FATAL_FAILURE(check_output(prefix, text, params, result));
    if (!params.reversed_parsing_file.empty()) ASSERT_NO_FATAL_FAILURE(verify_reversed(text, params));
}

/* draws a text with symbols of type sym_t, random or repetitive over a random alphabet: for one-byte symbols drawn from
   all byte values (see random_byte_alphabet), else of up to max_sigma symbols that are min_symbol + c or, with
   probability 1/2, a random value of at least min_symbol */
template <typename sym_t>
std::vector<sym_t> random_text(bool repetitive)
{
    std::vector<sym_t> alphabet;

    if constexpr (sizeof(sym_t) == 1) {
        alphabet = random_byte_alphabet(max_sigma, gen);
    } else {
        for (uint64_t c = 0, sigma = random_in(1, max_sigma); c < sigma; c++) {
            alphabet.push_back(random_in(0, 1) == 0 ? sym_t(pfp_rlbwt::min_symbol + c)
                : sym_t(random_in(pfp_rlbwt::min_symbol, max_value_of<sym_t>())));
        }
    }

    const uint64_t sigma = alphabet.size();
    std::vector<sym_t> text;

    if (repetitive) {
        const std::vector<uint64_t> ranks = generate_repetitive_input<std::vector<uint64_t>>(
            random_repetitive_params(random_in(1, text_length), gen), 0, sigma - 1);
        for (uint64_t c : ranks) text.push_back(alphabet[c]);
    } else {
        text.resize(random_in(0, text_length));
        for (sym_t& c : text) c = alphabet[random_in(0, sigma - 1)];
    }

    return text;
}

// a byte file and the transformation it is read with in the FASTA mode
struct byte_input {
    std::string path; // the temporary file
    std::string file; // the bytes of the file, of a compressed file after the decompression
    std::optional<pfp_rlbwt::fasta_transform> fasta; // the transformation (none: the text is the file)
};

/* draws a byte file: with probability 1/2 a text of random_text (see write_random_format), else a FASTA file (see
   write_random_fasta_file) read with an alphabet of random_fasta_alphabet */
byte_input random_byte_input(bool repetitive)
{
    byte_input input;
    input.path = temporary_file_path("pfp-rlbwt-test-input-");

    if (random_in(0, 1) == 0) {
        const std::vector<uint8_t> text = random_text<uint8_t>(repetitive);
        input.file.assign(text.begin(), text.end());
        write_random_format(input.path, input.file, gen);
        return input;
    }

    input.file = write_random_fasta_file(input.path, text_length, num_byte_values - 1, gen);
    input.fasta.emplace(random_fasta_alphabet(gen));
    return input;
}

/* builds the output for a byte file with the given parameters as pfp-rlbwt does (see rlbwt::build_byte_file), read
   reversed with probability 1/2, and compares it with the expected output for its text, whose bytes are replaced by
   their ranks among the distinct bytes plus min_symbol if one is below min_symbol; these bytes are then stored in the
   runs file (see section_byte_map) */
void verify_byte_input(const byte_input& input, pfp_rlbwt::params params)
{
    const std::string prefix = temporary_file_path("pfp-rlbwt-test-");
    file_remover remover { output_files(prefix) };
    remover.paths.push_back(input.path);
    const bool reverse = random_in(0, 1) != 0;
    const pfp_rlbwt::result result = rlbwt::build_byte_file(input.path, input.fasta ? &*input.fasta : nullptr, reverse,
        pfp_rlbwt::min_symbol, params, params.num_threads, false,
        [&](const auto& text) { return pfp_rlbwt::build(text, prefix, params); });
    forget_input(input.path);

    std::string text = input.fasta ? reference_fasta_text(input.file, *input.fasta) : input.file;
    if (reverse) std::reverse(text.begin(), text.end());
    std::vector<uint8_t> bytes(text.begin(), text.end()); // the distinct bytes of the text in increasing order
    std::sort(bytes.begin(), bytes.end());
    bytes.erase(std::unique(bytes.begin(), bytes.end()), bytes.end());
    const bool mapped = !bytes.empty() && bytes[0] < pfp_rlbwt::min_symbol;

    // returns the symbol of the byte c in the BWT
    auto symbol_of = [&](uint8_t c) -> uint64_t {
        if (!mapped) return c;
        return pfp_rlbwt::min_symbol + (std::lower_bound(bytes.begin(), bytes.end(), c) - bytes.begin());
    };

    // the section of the byte map: min_symbol and the distinct bytes
    pfp_rlbwt::run_data_file file;
    ASSERT_TRUE(file.open(prefix + pfp_rlbwt::ext_runs));
    std::string section;
    ASSERT_EQ(file.read_section(pfp_rlbwt::section_byte_map, section), mapped);
    rlbwt::byte_map map;
    ASSERT_EQ(map.load(file), mapped);

    if (mapped) {
        uint64_t smallest;
        ASSERT_GE(section.size(), sizeof(smallest));
        std::memcpy(&smallest, section.data(), sizeof(smallest));
        EXPECT_EQ(smallest, pfp_rlbwt::min_symbol);
        EXPECT_EQ(section.substr(sizeof(smallest)), std::string(bytes.begin(), bytes.end()));
        for (uint8_t c : bytes) ASSERT_EQ(map.byte_of(symbol_of(c)), c);
    }

    // the symbols of the text, one byte each unless they are mapped to 16-bit symbols
    std::vector<uint64_t> symbols;
    for (char c : text) symbols.push_back(symbol_of(uint8_t(c)));

    if (!mapped || pfp_rlbwt::min_symbol + bytes.size() <= num_byte_values) {
        const std::vector<uint8_t> expected(symbols.begin(), symbols.end());
        ASSERT_NO_FATAL_FAILURE(check_output(prefix, expected, params, result));
        if (!params.reversed_parsing_file.empty()) ASSERT_NO_FATAL_FAILURE(verify_reversed(expected, params));
    } else {
        const std::vector<uint16_t> expected(symbols.begin(), symbols.end());
        ASSERT_NO_FATAL_FAILURE(check_output(prefix, expected, params, result));
        if (!params.reversed_parsing_file.empty()) ASSERT_NO_FATAL_FAILURE(verify_reversed(expected, params));
    }
}

// returns a functionality of run_fuzz that checks the construction on random inputs with symbols of type sym_t; a
// parallel one builds with one thread, a serial one with up to max_threads threads (see random_params)
template <typename sym_t>
fuzz_functionality fuzz(const std::string& name, bool repetitive, bool parallel = true)
{
    if constexpr (sizeof(sym_t) == 1) {
        return { name, [repetitive](uint64_t) { verify_byte_input(random_byte_input(repetitive), random_params()); },
            parallel };
    } else {
        return { name, [repetitive](uint64_t) { verify_build(random_text<sym_t>(repetitive), random_params()); },
            parallel };
    }
}

// returns a transformation of FASTA files with random options
pfp_rlbwt::fasta_transform random_fasta_transform()
{
    pfp_rlbwt::fasta_transform transform(random_in(0, 1) == 0 ? "ACGT" : "ACGTN",
        uint8_t(fasta_separators[random_in(0, fasta_separators.size() - 1)]), random_in(0, 1) == 0);
    if (random_in(0, 1) == 0) transform.in_alphabet.fill(1);
    transform.separator_before_first_record = random_in(0, 1) == 0;
    transform.lines_before_first_header = random_in(0, 1) == 0;
    transform.carriage_return = pfp_rlbwt::fasta_transform::carriage_return_t(
        random_in(pfp_rlbwt::fasta_transform::_dropped, pfp_rlbwt::fasta_transform::_kept));
    return transform;
}

// a line event of scan_fasta_lines: '>' header_start, 'b' header bytes, 's' sequence symbols, 'e' line_end
struct fasta_event {
    char kind;
    std::string bytes; // the header bytes ('b')
    uint64_t value = 0; // the number of symbols ('s'), 2 * header + after_cr ('e')
    bool operator==(const fasta_event&) const = default;
};

// appends an event; consecutive header bytes and consecutive sequence symbols are merged
void add_fasta_event(std::vector<fasta_event>& events, fasta_event event)
{
    if ((event.kind == 'b' && event.bytes.empty()) || (event.kind == 's' && event.value == 0)) return;

    if (!events.empty() && events.back().kind == event.kind && (event.kind == 'b' || event.kind == 's')) {
        events.back().bytes += event.bytes;
        events.back().value += event.value;
    } else {
        events.push_back(event);
    }
}

// a chunk of scan_fasta_lines that records its line events
struct fasta_event_chunk : pfp_rlbwt::fasta_chunk {
    std::vector<fasta_event> events;

    void header_start() { add_fasta_event(events, { '>' }); }
    void header_bytes(const uint8_t* b, uint64_t len) { add_fasta_event(events, { 'b', { (const char*) b, len } }); }
    void sequence_symbols(uint64_t count) { add_fasta_event(events, { 's', {}, count }); }
    void line_end(bool header, bool after_cr) { add_fasta_event(events, { 'e', {}, uint64_t(2 * header + after_cr) }); }
};

// a random FASTA file with a random transformation, its text, the symbol frequencies of the text and its line events
struct fasta_case {
    pfp_rlbwt::fasta_transform transform;
    std::string file;
    std::string text;
    std::array<uint64_t, 256> freq {};
    std::vector<fasta_event> events;
};

/* draws a random FASTA file (of random bytes, or with up to max_long_lines long header and sequence lines) and applies
   the transformation to its bytes one after another */
fasta_case random_fasta_case(bool long_lines = false)
{
    fasta_case f;
    f.transform = random_fasta_transform();
    const pfp_rlbwt::fasta_transform& transform = f.transform;
    std::string& file = f.file;

    if (long_lines) {
        for (uint64_t k = random_in(1, max_long_lines); k > 0; k--) {
            if (random_in(0, 1) == 0) file.push_back(char(pfp_rlbwt::fasta_header_marker));
            const uint64_t len = random_in(1, max_long_line_windows * direct_reader::block);

            for (uint64_t i = 0; i < len; i++) {
                file.push_back(fasta_long_line_bytes[random_in(0, fasta_long_line_bytes.size() - 1)]);
            }

            file.push_back(char(pfp_rlbwt::fasta_line_feed));
        }
    } else {
        file.assign(random_in(0, text_length), 0);
        for (char& c : file) c = fasta_bytes[random_in(0, fasta_bytes.size() - 1)];
        if (random_in(0, 1) == 0 && !file.empty()) file[0] = char(pfp_rlbwt::fasta_header_marker);
    }

    std::string& text = f.text;
    std::array<uint64_t, 256>& freq = f.freq;
    std::vector<fasta_event>& events = f.events;
    pfp_rlbwt::fasta_transform::state_t state;

    for (uint64_t i = 0; i < file.size(); i++) {
        uint8_t c = 0;
        const uint8_t byte = uint8_t(file[i]);
        const bool line_feed_follows = i + 1 < file.size() && uint8_t(file[i + 1]) == pfp_rlbwt::fasta_line_feed;
        const bool dropped_cr = byte == pfp_rlbwt::fasta_carriage_return
            && (transform.carriage_return == pfp_rlbwt::fasta_transform::_dropped
                || (transform.carriage_return == pfp_rlbwt::fasta_transform::_dropped_before_line_feed
                    && line_feed_follows));
        const pfp_rlbwt::fasta_transform::state_t before = state;
        const pfp_rlbwt::fasta_transform::step_t step = transform.step(byte, state, c, [&] { return line_feed_follows; });

        if (byte == pfp_rlbwt::fasta_line_feed) {
            add_fasta_event(events, { 'e', {}, uint64_t(2 * before.in_header
                + (i > 0 && uint8_t(file[i - 1]) == pfp_rlbwt::fasta_carriage_return)) });
        } else if (state.in_header && !before.in_header) {
            add_fasta_event(events, { '>' });
        } else if (before.in_header && !dropped_cr) {
            add_fasta_event(events, { 'b', std::string(1, char(byte)) });
        }

        if (step == pfp_rlbwt::fasta_transform::_symbol) add_fasta_event(events, { 's', {}, 1 });
        if (step == pfp_rlbwt::fasta_transform::_separator) c = transform.separator;
        if (step == pfp_rlbwt::fasta_transform::_nothing) continue;
        text.push_back(char(c));
        freq[c]++;
    }

    return f;
}

/* checks the parallel scan of a random FASTA file (with random chunk sizes and sample periods), its line events and
   the text that fasta_source reads from it (from the file and from memory, reversed or not, mapped or not, with the
   samples of the scan or with samples it computes itself) against the transformation applied to the bytes one after
   another */
void verify_fasta()
{
    const fasta_case f = random_fasta_case();
    const pfp_rlbwt::fasta_transform& transform = f.transform;
    const std::string& file = f.file;
    const std::string& text = f.text;
    const pfp_rlbwt::memory_file bytes(reinterpret_cast<const uint8_t*>(file.data()), file.size());
    const uint64_t num_threads = random_in(1, max_threads);

    std::vector<fasta_event> scanned_events;
    const pfp_rlbwt::fasta_scan scan = pfp_rlbwt::scan_fasta_lines<fasta_event_chunk>([&] { return bytes; }, transform,
        { .num_threads = num_threads, .sample_period = random_in(1, max_sample_period),
          .min_chunk_bytes = random_in(1, file.size() + 1) },
        [&](fasta_event_chunk& chunk, uint64_t) {
            for (const fasta_event& event : chunk.events) add_fasta_event(scanned_events, event);
        });
    ASSERT_EQ(scan.text_size, text.size());
    ASSERT_EQ(scan.freq, f.freq);
    ASSERT_TRUE(scanned_events == f.events);

    const std::string path = temporary_file_path("pfp-rlbwt-test-fasta-");
    const file_remover remover { { path } };
    std::ofstream(path, std::ios::binary).write(file.data(), file.size());
    // reverses the byte values
    std::array<uint8_t, 256> map;
    for (uint64_t c = 0; c < map.size(); c++) map[c] = uint8_t(map.size() - 1 - c);

    for (bool in_memory : { false, true }) {
        for (bool reverse : { false, true }) {
            const bool mapped = random_in(0, 1) == 0;
            const pfp_rlbwt::fasta_sample* samples = random_in(0, 1) == 0 ? scan.samples.data() : nullptr;
            std::string expected = text;
            if (mapped) for (char& c : expected) c = char(map[uint8_t(c)]);
            if (reverse) std::reverse(expected.begin(), expected.end());

            const pfp_rlbwt::fasta_source<uint8_t> src = in_memory
                ? pfp_rlbwt::fasta_source<uint8_t>(reinterpret_cast<const uint8_t*>(file.data()), file.size(),
                    text.size(), transform, samples, scan.samples.size(), reverse, mapped ? &map : nullptr,
                    num_threads)
                : pfp_rlbwt::fasta_source<uint8_t>(path, text.size(), transform, samples, scan.samples.size(),
                    reverse, mapped ? &map : nullptr, num_threads);
            if (text.empty()) continue;
            std::unique_ptr<pfp_rlbwt::text_source<uint8_t>::reader> reader = src.new_reader();
            std::string read(text.size(), 0);

            // consecutive ranges, then random ones
            for (uint64_t pos = 0; pos < text.size();) {
                const uint64_t len = random_in(1, text.size() - pos);
                reader->read(pos, len, reinterpret_cast<uint8_t*>(read.data() + pos));
                pos += len;
            }

            ASSERT_EQ(read, expected) << "in memory: " << in_memory << ", reverse: " << reverse;

            for (uint64_t k = 0; k < fasta_random_reads; k++) {
                const uint64_t pos = random_in(0, text.size() - 1);
                const uint64_t len = random_in(1, text.size() - pos);
                reader->read(pos, len, reinterpret_cast<uint8_t*>(read.data()));
                ASSERT_EQ(read.substr(0, len), expected.substr(pos, len)) << pos << " " << len;
            }
        }
    }

    // 16-bit symbols: the byte c is read as c + 256
    std::array<uint16_t, 256> wide_map;
    for (uint64_t c = 0; c < wide_map.size(); c++) wide_map[c] = uint16_t(c + wide_map.size());
    const pfp_rlbwt::fasta_source<uint16_t> wide(reinterpret_cast<const uint8_t*>(file.data()), file.size(),
        text.size(), transform, scan.samples.data(), scan.samples.size(), false, &wide_map);
    if (text.empty()) return;
    std::vector<uint16_t> wide_read(text.size());
    wide.new_reader()->read(0, text.size(), wide_read.data());
    for (uint64_t i = 0; i < text.size(); i++) ASSERT_EQ(wide_read[i], wide_map[uint8_t(text[i])]) << i;
}

// returns the map that renames the symbols of a text by decreasing frequency to min_symbol, min_symbol + 1, ...
std::array<uint8_t, 256> frequency_map(const std::array<uint64_t, 256>& freq)
{
    std::vector<uint8_t> symbols;
    for (uint64_t c = 0; c < freq.size(); c++) if (freq[c] != 0) symbols.push_back(uint8_t(c));
    std::stable_sort(symbols.begin(), symbols.end(), [&](uint8_t a, uint8_t b) { return freq[a] > freq[b]; });
    std::array<uint8_t, 256> map {};
    for (uint64_t i = 0; i < symbols.size(); i++) map[symbols[i]] = uint8_t(pfp_rlbwt::min_symbol + i);
    return map;
}

/* checks the readers of the ranges of a random FASTA file (see fasta_ranges) against the transformation applied to the
   bytes one after another: the text of each range and after it, the lengths of the ranges, the line events and the
   samples; then that build from the ranges counts the symbol frequencies and writes the same files as build from the
   text renamed by the frequency map */
void verify_fasta_ranges(bool long_lines)
{
    const fasta_case f = random_fasta_case(long_lines);
    const std::string& text = f.text;
    // long lines are read from the file, whose reader reads windows (see fasta_range_start)
    const bool in_memory = !long_lines && random_in(0, 1) == 0;
    const std::string path = temporary_file_path("pfp-rlbwt-test-fasta-");
    const file_remover remover { { path } };
    std::ofstream(path, std::ios::binary).write(f.file.data(), f.file.size());
    const uint64_t sample_period = random_in(0, max_sample_period);
    std::vector<fasta_event> merged_events;

    // the ranges of the FASTA file, from the file or from memory
    auto new_ranges = [&](pfp_rlbwt::fasta_ranges<fasta_event_chunk>::map_fnc_t map_of) {
        pfp_rlbwt::fasta_ranges<fasta_event_chunk>::merge_fnc_t merge = [&](fasta_event_chunk& chunk, uint64_t) {
            for (const fasta_event& event : chunk.events) add_fasta_event(merged_events, event);
        };

        return in_memory
            ? std::make_unique<pfp_rlbwt::fasta_ranges<fasta_event_chunk>>(
                reinterpret_cast<const uint8_t*>(f.file.data()), f.file.size(), f.transform, map_of, merge,
                sample_period)
            : std::make_unique<pfp_rlbwt::fasta_ranges<fasta_event_chunk>>(path, f.transform, map_of, merge,
                sample_period);
    };

    const auto map_of = [](const pfp_rlbwt::fasta_scan& scan) { return frequency_map(scan.freq); };
    std::unique_ptr<pfp_rlbwt::fasta_ranges<fasta_event_chunk>> ranges = new_ranges(map_of);
    const uint64_t p = random_in(1, max_threads);
    ranges->split(p);
    constexpr uint64_t unknown = pfp_rlbwt::text_ranges<uint8_t>::unknown_length;
    uint64_t start = 0; // the position in the text of the first symbol of range i

    for (uint64_t i = 0; i < p; i++) {
        std::unique_ptr<pfp_rlbwt::text_ranges<uint8_t>::reader> reader = ranges->open(i, nullptr);
        std::string read; // the symbols read from the start of the range on: the range and one block after it
        uint64_t range_len = unknown;
        bool ended = false; // the text has ended

        while (range_len == unknown || read.size() <= range_len) {
            uint64_t len;
            const uint8_t* block = reader->next(random_in(1, max_fasta_block), len);
            ended = len == 0;
            if (ended) break;

            // a block ends at the end of the range or lies after it
            if (range_len == unknown && reader->range_length() != unknown) {
                range_len = reader->range_length();
                ASSERT_TRUE(range_len == read.size() || range_len == read.size() + len) << i;
            }

            read.append(reinterpret_cast<const char*>(block), len);
        }

        range_len = reader->range_length();
        ASSERT_NE(range_len, unknown) << i;
        ASSERT_EQ(read, text.substr(start, read.size())) << i;
        if (ended) ASSERT_EQ(start + read.size(), text.size()) << i;
        start += range_len;
    }

    ASSERT_EQ(start, text.size());
    const std::array<uint8_t, 256>* ranges_map = ranges->ranges_read(&f.freq);
    ASSERT_NE(ranges_map, nullptr);
    const std::array<uint8_t, 256> map = *ranges_map;
    ASSERT_EQ(map, frequency_map(f.freq));
    const pfp_rlbwt::fasta_scan& scan = ranges->scan();
    ASSERT_EQ(scan.text_size, text.size());
    ASSERT_TRUE(merged_events == f.events);

    // the samples: reads that start at them
    if (sample_period != 0 && !text.empty()) {
        const pfp_rlbwt::fasta_source<uint8_t> src(reinterpret_cast<const uint8_t*>(f.file.data()), f.file.size(),
            text.size(), f.transform, scan.samples.data(), scan.samples.size());
        std::unique_ptr<pfp_rlbwt::text_source<uint8_t>::reader> reader = src.new_reader();
        std::string read(text.size(), 0);

        for (uint64_t k = 0; k < fasta_random_reads; k++) {
            const uint64_t pos = random_in(0, text.size() - 1);
            const uint64_t len = random_in(1, text.size() - pos);
            reader->read(pos, len, reinterpret_cast<uint8_t*>(read.data()));
            ASSERT_EQ(read.substr(0, len), text.substr(pos, len)) << pos << " " << len;
        }
    }

    // build from the ranges against build from the renamed text
    if (text.empty() || long_lines) return;
    const pfp_rlbwt::params params = random_params();
    const std::string prefix = temporary_file_path("pfp-rlbwt-test-");
    const std::string expected_prefix = temporary_file_path("pfp-rlbwt-test-");
    file_remover output_remover { output_files(prefix) };
    for (const std::string& file : output_files(expected_prefix)) output_remover.paths.push_back(file);
    merged_events.clear();
    ranges = new_ranges(map_of);
    const pfp_rlbwt::result result = pfp_rlbwt::build(*ranges, prefix, params);
    std::vector<uint8_t> renamed(text.begin(), text.end());
    for (uint8_t& c : renamed) c = map[c];
    if (!params.reversed_parsing_file.empty()) ASSERT_NO_FATAL_FAILURE(verify_reversed(renamed, params));
    const pfp_rlbwt::memory_source<uint8_t> source(renamed.data(), renamed.size());
    const pfp_rlbwt::result expected = pfp_rlbwt::build(source, expected_prefix, params);
    std::filesystem::remove(params.reversed_parsing_file);
    ASSERT_EQ(result.n_with_terminator, expected.n_with_terminator);
    ASSERT_EQ(result.r, expected.r);
    ASSERT_EQ(ranges->scan().freq, f.freq);
    ASSERT_TRUE(merged_events == f.events);
    const std::vector<std::string> files = output_files(prefix), expected_files = output_files(expected_prefix);

    for (uint64_t k = 0; k < files.size(); k++) {
        ASSERT_EQ(std::filesystem::exists(files[k]), std::filesystem::exists(expected_files[k])) << files[k];
        if (std::filesystem::exists(files[k])) ASSERT_EQ(read_bytes(files[k]), read_bytes(expected_files[k])) << files[k];
    }
}

} // namespace

TEST(test_pfp_rlbwt, random_8_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint8_t>("random 8 bit or FASTA", false) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, repetitive_8_bit)
{
    // serial, such that the constructions use several threads
    run_fuzz("pfp-rlbwt", { fuzz<uint8_t>("repetitive 8 bit or FASTA", true, false) }, fuzz_iterations(),
        &text_length);
}

TEST(test_pfp_rlbwt, repetitive_16_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint16_t>("repetitive 16 bit", true) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, repetitive_24_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint24_t>("repetitive 24 bit", true) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, repetitive_32_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint32_t>("repetitive 32 bit", true) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, random_40_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint40_t>("random 40 bit", false) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, random_48_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint48_t>("random 48 bit", false) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, repetitive_48_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint48_t>("repetitive 48 bit", true) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, repetitive_56_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint56_t>("repetitive 56 bit", true) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, random_64_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint64_t>("random 64 bit", false) }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, repetitive_64_bit)
{
    run_fuzz("pfp-rlbwt", { fuzz<uint64_t>("repetitive 64 bit", true) }, fuzz_iterations(), &text_length);
}

/* checks the compressed format on a random text whose runs fill several batches of the compressed writer, with LCP
   blocks of 1 value, of sizes that do not divide the runs of a batch and of more values than a batch has runs */
TEST(test_pfp_rlbwt, lcp_blocks_across_batches)
{
    constexpr uint64_t sigma = 4;
    std::vector<uint8_t> text(batches_text_length);
    for (uint8_t& c : text) c = uint8_t(pfp_rlbwt::min_symbol + random_in(0, sigma - 1));

    for (uint64_t lcp_values_per_block :
        { uint64_t { 1 }, uint64_t { 7 }, uint64_t { 1000 }, batches_text_length / 4 }) {
        pfp_rlbwt::params params;
        params.format = pfp_rlbwt::file_format::compressed;
        params.num_threads = random_in(2, max_threads);
        params.runs_per_block = pfp_rlbwt::byte_bits;
        params.runs_per_symbol_sample = random_in(1, params.runs_per_block);
        params.lcp_values_per_block = lcp_values_per_block;
        params.write_sa_samples = random_in(0, 1) != 0;
        params.write_lcp_samples = true;
        verify_build(text, params);
    }
}

TEST(test_pfp_rlbwt, fasta_source)
{
    run_fuzz("pfp-rlbwt-fasta", { { "random FASTA files", [](uint64_t) { verify_fasta(); }, false } },
        fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, fasta_ranges)
{
    run_fuzz("pfp-rlbwt-fasta-ranges", {
        { "random FASTA files", [](uint64_t) { verify_fasta_ranges(false); }, true }
    }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, fasta_ranges_long_lines)
{
    run_fuzz("pfp-rlbwt-fasta-ranges", {
        { "FASTA files with long lines", [](uint64_t) { verify_fasta_ranges(true); }, true }
    }, fuzz_iterations(), &text_length);
}

TEST(test_pfp_rlbwt, file_source)
{
    const std::string text = generate_repetitive_input<std::string>(
        random_repetitive_params(max_text_length, gen), 'a', 'd');
    const std::string file = temporary_file_path("pfp-rlbwt-test-file-");
    const file_remover remover { { file } };
    std::ofstream(file, std::ios::binary).write(text.data(), text.size());

    for (bool reverse : { false, true }) {
        // swaps 'a' and 'd'
        std::array<uint8_t, 256> map;
        for (uint64_t c = 0; c < map.size(); c++) map[c] = uint8_t(c == 'a' ? 'd' : c == 'd' ? 'a' : c);

        for (bool mapped : { false, true }) {
            std::string expected = text;
            if (mapped) for (char& c : expected) c = char(map[uint8_t(c)]);
            if (reverse) std::reverse(expected.begin(), expected.end());
            pfp_rlbwt::file_source<uint8_t> src(file, reverse, mapped ? &map : nullptr);
            std::unique_ptr<pfp_rlbwt::text_source<uint8_t>::reader> reader = src.new_reader();
            std::string read(text.size(), 0);
            reader->read(0, text.size(), (uint8_t*) read.data());
            EXPECT_EQ(read, expected);
        }
    }

    // a file of 16-bit symbols, read reversed
    std::vector<uint16_t> wide(text.begin(), text.end());
    std::ofstream(file, std::ios::binary).write((const char*) wide.data(), wide.size() * sizeof(uint16_t));
    pfp_rlbwt::file_source<uint16_t> src(file, true);
    std::vector<uint16_t> read(wide.size());
    src.new_reader()->read(0, wide.size(), read.data());
    std::reverse(wide.begin(), wide.end());
    EXPECT_EQ(read, wide);

    // a file of 24-bit symbols, read reversed
    std::vector<uint24_t> packed;
    for (uint64_t i = 0; i < text.size(); i++) packed.emplace_back(uint64_t(uint8_t(text[i])) << (8 * (i % 3)));
    std::ofstream(file, std::ios::binary).write((const char*) packed.data(), packed.size() * sizeof(uint24_t));
    pfp_rlbwt::file_source<uint24_t> packed_src(file, true);
    std::vector<uint24_t> packed_read(packed.size());
    packed_src.new_reader()->read(0, packed.size(), packed_read.data());
    std::reverse(packed.begin(), packed.end());
    for (uint64_t i = 0; i < packed.size(); i++) ASSERT_EQ(uint64_t(packed_read[i]), uint64_t(packed[i])) << i;
}

// checks that a window that overflows the text length, invalid block sizes and invalid extra sections throw, and that
// the default block sizes work with all samples in both formats
TEST(test_pfp_rlbwt, word_ids)
{
    // ids below 2^24 (3 bytes each) and then also larger ones (4 bytes each, see word_id_vector)
    for (uint64_t rep = 0; rep < 8; rep++) {
        const uint64_t num = random_in(1, pfp_rlbwt::block_vector<uint32_t>::min_block_size * 32);
        const uint64_t small = random_in(0, num); // the ids before it are below 2^24
        std::vector<uint32_t> ids(num);

        for (uint64_t i = 0; i < num; i++) {
            const uint64_t max_id = i < small ? (uint64_t { 1 } << 24) - 1 : std::numeric_limits<uint32_t>::max();
            ids[i] = uint32_t(random_in(0, max_id));
        }

        pfp_rlbwt::word_id_vector v;
        for (uint32_t id : ids) v.push_back(id);
        if (random_in(0, 1) == 0) v.shrink_to_fit();
        ASSERT_EQ(v.size(), num);
        EXPECT_EQ(v.front(), ids.front());
        EXPECT_EQ(v.back(), ids.back());
        const uint64_t first = random_in(0, num);
        pfp_rlbwt::word_id_vector::reader in(v, first);
        for (uint64_t i = first; i < num; i++) ASSERT_EQ(in.next(), ids[i]) << i;

        // the ids of the blocks from the last to the first one, and a sequence of the blocks in this order
        std::vector<uint32_t> backward, expected_blocks;
        pfp_rlbwt::word_id_vector blocks;

        v.for_each_block_backward([&](const uint8_t* bytes, uint64_t size, uint8_t width) {
            const uint64_t padding = pfp_rlbwt::word_id_vector::long_bytes - width;
            pfp_rlbwt::malloc_array_t<uint8_t> block = pfp_rlbwt::new_malloc_array<uint8_t>(size * width + padding);
            std::memcpy(block.get(), bytes, size * width);
            blocks.append_block(std::move(block), size, width);
            std::vector<uint32_t> block_ids(size, 0);
            for (uint64_t i = 0; i < size; i++) std::memcpy(&block_ids[i], bytes + i * width, width);
            expected_blocks.insert(expected_blocks.end(), block_ids.begin(), block_ids.end());
            backward.insert(backward.end(), block_ids.rbegin(), block_ids.rend());
        });

        EXPECT_EQ(backward, std::vector<uint32_t>(ids.rbegin(), ids.rend()));
        ASSERT_EQ(blocks.size(), num);
        pfp_rlbwt::word_id_vector::reader block_reader(blocks);
        for (uint64_t i = 0; i < num; i++) ASSERT_EQ(block_reader.next(), expected_blocks[i]) << i;
        std::vector<uint32_t> moved(num);
        v.move_to([&](uint64_t i, uint32_t id) { moved[i] = id; }, random_in(1, max_threads));
        EXPECT_EQ(moved, ids);
    }
}

TEST(test_pfp_rlbwt, parameter_limits)
{
    const std::vector<uint16_t> text = random_text<uint16_t>(true);
    pfp_rlbwt::memory_source<uint16_t> source(text.data(), text.size());
    const std::string prefix = temporary_file_path("pfp-rlbwt-test-");
    const file_remover remover { output_files(prefix) };

    // n + window does not fit into 64 bits
    pfp_rlbwt::params huge_window;
    huge_window.window = std::numeric_limits<uint64_t>::max();
    EXPECT_THROW(pfp_rlbwt::build(source, prefix, huge_window), std::invalid_argument);

    // blocks that are empty or no multiple of 8 runs, symbol samples beyond a block
    for (uint64_t runs_per_block : { uint64_t { 0 }, uint64_t { pfp_rlbwt::byte_bits + 1 } }) {
        pfp_rlbwt::params invalid;
        invalid.runs_per_block = runs_per_block;
        EXPECT_THROW(pfp_rlbwt::build(source, prefix, invalid), std::invalid_argument);
    }

    for (uint64_t period : { uint64_t { 0 }, pfp_rlbwt::params().runs_per_block + 1 }) {
        pfp_rlbwt::params invalid;
        invalid.runs_per_symbol_sample = period;
        EXPECT_THROW(pfp_rlbwt::build(source, prefix, invalid), std::invalid_argument);
    }

    // empty LCP blocks
    pfp_rlbwt::params no_lcp_values;
    no_lcp_values.lcp_values_per_block = 0;
    EXPECT_THROW(pfp_rlbwt::build(source, prefix, no_lcp_values), std::invalid_argument);

    // an extra section with an identifier of a section of build, and two extra sections with the same identifier
    const auto write_nothing = [](std::ostream&) { };
    pfp_rlbwt::params reserved_id;
    reserved_id.extra_sections.push_back({ pfp_rlbwt::section_lcp_blocks, write_nothing });
    EXPECT_THROW(pfp_rlbwt::build(source, prefix, reserved_id), std::invalid_argument);
    pfp_rlbwt::params equal_ids;
    equal_ids.extra_sections.push_back({ pfp_rlbwt::first_extra_section, write_nothing });
    equal_ids.extra_sections.push_back({ pfp_rlbwt::first_extra_section, write_nothing });
    EXPECT_THROW(pfp_rlbwt::build(source, prefix, equal_ids), std::invalid_argument);

    for (pfp_rlbwt::file_format format : { pfp_rlbwt::file_format::plain, pfp_rlbwt::file_format::compressed }) {
        pfp_rlbwt::params all;
        all.format = format;
        all.write_sa_samples = all.write_lcp_samples = all.write_sa = all.write_lcp = true;
        verify_build(text, all);
    }
}
