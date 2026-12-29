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
 * @file reversed_parsing.tpp
 * @brief the implementation of reversed_parsing.hpp
 */

#ifndef PFP_RLBWT_PFP_RLBWT_CONSTRUCTION_REVERSED_PARSING_TPP
#define PFP_RLBWT_PFP_RLBWT_CONSTRUCTION_REVERSED_PARSING_TPP

#include <pfp_rlbwt/construction/reversed_parsing.hpp>

namespace pfp_rlbwt {

// the number of phrase runs per word of thread_phrases::multi_runs
inline constexpr uint64_t runs_per_word = std::numeric_limits<uint64_t>::digits;

inline reversed_parsing_layout::reversed_parsing_layout(const reversed_parsing_fields& fields,
    const std::vector<reversed_part_fields>& part_fields, uint64_t symbol_bytes)
    : start_bytes(value_bytes(fields.dictionary_size)), occ_bytes(value_bytes(fields.num_phrases))
{
    uint64_t offset = 0; // the offset after the last array

    // returns the offset of an array of the given size, which follows the last array
    auto append = [&](uint64_t bytes) { return std::exchange(offset, offset + bytes); };

    append(sizeof(reversed_parsing_fields));
    parts = append(part_fields.size() * sizeof(reversed_part_fields));
    repeated_words = append(fields.num_repeated_words * sizeof(uint64_t));
    word_start = append((fields.num_words + 1) * start_bytes);
    num_occ = append(fields.num_words * occ_bytes);
    text = append(fields.dictionary_size * symbol_bytes);
    word_rank = append(fields.num_words * sizeof(uint32_t));

    for (const reversed_part_fields& part : part_fields) {
        ids.push_back(append(part.num_long_ids * word_id_vector::long_bytes
            + (part.num_runs - part.num_long_ids) * word_id_vector::short_bytes));
        multi_runs.push_back(append(div_ceil(part.num_runs, runs_per_word) * sizeof(uint64_t)));
        copies.push_back(append(part.copies_bytes));
    }
}

template <typename sym_t>
inline bool reversed_less(const sym_t* a, uint64_t a_len, const sym_t* b, uint64_t b_len)
{
    const sym_t* a_end = a + a_len;
    const sym_t* b_end = b + b_len;
    uint64_t left = std::min(a_len, b_len); // the number of symbols that are not compared yet

    // the last symbol of the symbols in a 64-bit word is its most significant one (little endian)
    if constexpr (sizeof(uint64_t) % sizeof(sym_t) == 0) {
        constexpr uint64_t symbols_per_word = sizeof(uint64_t) / sizeof(sym_t);

        for (; left >= symbols_per_word; left -= symbols_per_word) {
            a_end -= symbols_per_word;
            b_end -= symbols_per_word;
            uint64_t x, y;
            std::memcpy(&x, a_end, sizeof(x));
            std::memcpy(&y, b_end, sizeof(y));
            if (x != y) return x < y;
        }
    }

    for (; left > 0; left--) {
        a_end--;
        b_end--;
        if (*a_end != *b_end) return *a_end < *b_end;
    }

    return a_len < b_len;
}

// returns the word of T^R that corresponds to the word s[0..len-1] of T if s contains a dollar, i.e., if it is the first
// or the last phrase (see reversed_parsing.hpp)
template <typename sym_t>
inline std::vector<sym_t> reverse_word_with_dollar(const sym_t* s, uint64_t len, uint64_t w)
{
    const bool first = s[0] == dollar, last = s[len - 1] == dollar;
    std::vector<sym_t> reversed;
    if (last) reversed.push_back(sym_t(dollar));
    reversed.insert(reversed.end(), std::make_reverse_iterator(s + len - (last ? w : 0)),
        std::make_reverse_iterator(s + first));
    if (first) reversed.insert(reversed.end(), w, sym_t(dollar));
    return reversed;
}

// returns x with its bits in the reverse order
inline uint64_t reverse_bits(uint64_t x)
{
    x = ((x >> 1) & 0x5555555555555555ULL) | ((x & 0x5555555555555555ULL) << 1);
    x = ((x >> 2) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
    x = ((x >> 4) & 0x0f0f0f0f0f0f0f0fULL) | ((x & 0x0f0f0f0f0f0f0f0fULL) << 4);
    return __builtin_bswap64(x);
}

// writes consecutive bytes into a file, write_buffer_bytes bytes at once
class buffered_output {
private:
    positioned_output& out; // the file
    std::vector<uint8_t> buffer; // the bytes that are not written yet
    uint64_t offset; // the offset of buffer[0] in the file

public:
    buffered_output(positioned_output& out, uint64_t offset) : out(out), offset(offset)
    { buffer.reserve(write_buffer_bytes); }

    buffered_output(const buffered_output&) = delete;
    buffered_output& operator=(const buffered_output&) = delete;

    // writes the bytes in the buffer
    void flush()
    {
        if (!buffer.empty()) out.write(buffer.data(), buffer.size(), offset);
        offset += buffer.size();
        buffer.clear();
    }

    // returns a destination of size bytes, which are written after the bytes before them
    uint8_t* append(uint64_t size)
    {
        if (buffer.size() + size > write_buffer_bytes) flush();
        buffer.resize(buffer.size() + size);
        return buffer.data() + buffer.size() - size;
    }

    void write(const void* data, uint64_t size) { std::memcpy(append(size), data, size); }
};

/**
 * @brief writes the word ids of a part of T in the reverse order
 * @param runs the phrase runs of the part
 * @param out the file, at the offset of the ids
 */
inline void write_reversed_ids(const thread_phrases& runs, buffered_output&& out)
{
    // the number of ids that are written at once
    constexpr uint64_t max_ids = write_buffer_bytes / word_id_vector::long_bytes;

    runs.word_ids.for_each_block_backward([&](const uint8_t* bytes, uint64_t num, uint8_t width) {
        while (num > 0) {
            const uint64_t k = std::min(num, max_ids);
            uint8_t* dst = out.append(k * width);
            const uint8_t* src = bytes + num * width;

            for (uint64_t i = 0; i < k; i++) {
                src -= width;
                std::memcpy(dst + i * width, src, width);
            }

            num -= k;
        }
    });

    out.flush();
}

/**
 * @brief writes the bits thread_phrases::multi_runs of a part of T in the reverse order
 * @param runs the phrase runs of the part
 * @param out the file, at the offset of the bits
 */
inline void write_reversed_multi_runs(const thread_phrases& runs, buffered_output&& out)
{
    // the bits of the last word after the last phrase run are the first ones of the reversed words; they are skipped
    const uint64_t skipped = (runs_per_word - runs.num_runs % runs_per_word) % runs_per_word;
    uint64_t bits = 0; // the reversed word before the current one
    bool first = true;

    auto write = [&](uint64_t next) {
        const uint64_t word = skipped == 0 ? bits : (bits >> skipped) | (next << (runs_per_word - skipped));
        out.write(&word, sizeof(word));
    };

    runs.multi_runs.for_each_block_backward([&](const uint64_t* words, uint64_t num) {
        for (uint64_t k = num; k-- > 0;) {
            const uint64_t next = reverse_bits(words[k]);
            if (!first) write(next);
            bits = next;
            first = false;
        }
    });

    if (!first) write(0);
    out.flush();
}

/**
 * @brief writes the numbers of phrases thread_phrases::copies of a part of T in the reverse order
 * @param runs the phrase runs of the part
 * @param out the file, at the offset of the numbers
 */
inline void write_reversed_copies(const thread_phrases& runs, buffered_output&& out)
{
    // the last byte of a varint is the only one whose high bit is not set (see append_varint)
    std::array<uint8_t, div_ceil(std::numeric_limits<uint64_t>::digits, 7)> varint; // the current varint, reversed
    uint64_t len = 0; // the number of its bytes that have been read

    // writes the current varint
    auto finish = [&] {
        if (len == 0) return;
        uint8_t* dst = out.append(len);
        for (uint64_t i = 0; i < len; i++) dst[i] = varint[len - 1 - i];
        len = 0;
    };

    runs.copies.for_each_block_backward([&](const uint8_t* bytes, uint64_t num) {
        for (uint64_t k = num; k-- > 0;) {
            if (bytes[k] < 128) finish();
            varint[len++] = bytes[k];
        }
    });

    finish();
    out.flush();
}

template <typename sym_t>
inline void store_reversed_parsing(const parsing<sym_t>& prs, const std::string& path, uint16_t threads)
{
    const dictionary<sym_t>& dict = prs.dict;
    const uint64_t D = dict.num_words;
    const uint64_t w = prs.w;
    const uint64_t num_parts = prs.phrases_of_thread.size();
    // the words of T (by their ranks) that contain a dollar and the words of T^R that correspond to them
    std::vector<std::pair<uint64_t, std::vector<sym_t>>> with_dollar;
    auto word = [&](uint64_t s) { return dict.text.get() + dict.word_start[s]; }; // word s

    #pragma omp parallel for num_threads(threads)
    for (uint64_t s = 0; s < D; s++) {
        const uint64_t len = dict.length(s);
        if (word(s)[0] != dollar && word(s)[len - 1] != dollar) continue;

        #pragma omp critical
        with_dollar.emplace_back(s, reverse_word_with_dollar(word(s), len, w));
    }

    // returns the word of T^R that corresponds to word s of T if s contains a dollar, else nullptr
    auto dollar_word = [&](uint64_t s) -> const std::vector<sym_t>* {
        for (const auto& [rank, reversed] : with_dollar) if (rank == s) return &reversed;
        return nullptr;
    };

    // [0..D-1] order[s] = the rank of the word of T that corresponds to word s of T^R; the words with a dollar are
    // inserted after the other ones have been sorted
    std::vector<uint32_t> order;
    order.reserve(D);
    for (uint64_t s = 0; s < D; s++) if (dollar_word(s) == nullptr) order.push_back(uint32_t(s));

    comparison_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        return reversed_less(word(a), dict.length(a), word(b), dict.length(b));
    }, threads);

    for (const auto& [rank, reversed_word] : with_dollar) {
        const std::vector<sym_t>& reversed = reversed_word;
        order.insert(std::partition_point(order.begin(), order.end(), [&](uint32_t s) {
            if (const std::vector<sym_t>* other = dollar_word(s); other != nullptr) return *other < reversed;
            const sym_t* str = word(s);
            return std::lexicographical_compare(std::make_reverse_iterator(str + dict.length(s)),
                std::make_reverse_iterator(str), reversed.begin(), reversed.end());
        }), uint32_t(rank));
    }

    // [0..D-1] new_rank[s] = the rank of the word of T^R that corresponds to word s of T
    std::vector<uint32_t> new_rank(D);

    #pragma omp parallel for num_threads(threads)
    for (uint64_t s = 0; s < D; s++) new_rank[order[s]] = uint32_t(s);

    reversed_parsing_fields fields;
    fields.n = prs.n;
    fields.w = w;
    fields.num_phrases = prs.num_phrases;
    fields.num_phrase_runs = prs.num_phrase_runs;
    fields.max_symbol = prs.max_symbol;
    fields.position_bytes = prs.position_bytes;
    fields.num_words = D;
    fields.num_repeated_words = prs.repeated_words.size();
    fields.num_parts = num_parts;

    // the length of the word of T^R that corresponds to word s of T
    auto new_length = [&](uint64_t s) -> uint64_t {
        const std::vector<sym_t>* reversed = dollar_word(s);
        return reversed != nullptr ? reversed->size() : dict.length(s);
    };

    std::vector<uint64_t> word_start(D + 1); // the starts of the words of T^R (see dictionary::word_start)
    word_start[0] = 0;
    for (uint64_t s = 0; s < D; s++) word_start[s + 1] = word_start[s] + new_length(order[s]) + 1;
    fields.dictionary_size = word_start[D];

    // the parts with the first and with the last phrase run of T
    uint64_t first_part = 0, last_part = num_parts - 1;
    while (prs.phrases_of_thread[first_part].num_runs == 0) first_part++;
    while (prs.phrases_of_thread[last_part].num_runs == 0) last_part--;
    std::vector<reversed_part_fields> part_fields(num_parts);
    uint64_t before = num_parts; // the last part of T before the current one with phrase runs (num_parts: none)

    for (uint64_t u = 0; u < num_parts; u++) {
        const thread_phrases& runs = prs.phrases_of_thread[u];
        reversed_part_fields& part = part_fields[num_parts - 1 - u];
        if (runs.num_runs == 0) continue;
        part.num_runs = runs.num_runs;
        // the first phrase of T has one dollar, and w dollars in T^R; the last one has w dollars, and one in T^R
        part.length = runs.length + (u == first_part ? w - 1 : 0) - (u == last_part ? w - 1 : 0);
        // the last phrase run of the part of T^R is the first one of the part of T
        block_vector<uint8_t>::reader copies(runs.copies);
        part.last_copies = (runs.multi_runs.front() & 1) != 0 ? read_varint(copies) : 1;
        part.continues = before != num_parts && prs.continues[before];
        part.copies_bytes = runs.copies.size();

        runs.word_ids.for_each_block_backward([&](const uint8_t*, uint64_t num, uint8_t width) {
            if (width == word_id_vector::long_bytes) part.num_long_ids += num;
        });

        before = u;
    }

    std::vector<uint64_t> repeated_words; // the repeated words of T^R (see parsing::repeated_words)
    for (uint64_t s : prs.repeated_words) repeated_words.push_back(new_rank[s]);
    std::sort(repeated_words.begin(), repeated_words.end());

    const reversed_parsing_layout layout(fields, part_fields, sizeof(sym_t));
    parallel_output_file out(path);
    out.write(&fields, sizeof(fields), 0);
    out.write(part_fields.data(), num_parts * sizeof(reversed_part_fields), layout.parts);
    if (!repeated_words.empty()) out.write(repeated_words.data(), repeated_words.size() * sizeof(uint64_t), layout.repeated_words);

    // the dictionary and the ranks of the words
    run_on_threads(threads, [&](uint64_t t, uint64_t p) {
        const uint64_t beg = (t * D) / p, end = ((t + 1) * D) / p;
        buffered_output starts(out, layout.word_start + beg * layout.start_bytes);
        buffered_output occs(out, layout.num_occ + beg * layout.occ_bytes);
        buffered_output ranks(out, layout.word_rank + beg * sizeof(uint32_t));
        buffered_output text(out, layout.text + word_start[beg] * sizeof(sym_t));

        for (uint64_t s = beg; s < end; s++) {
            starts.write(&word_start[s], layout.start_bytes);
            const uint64_t occ = dict.num_occ[order[s]];
            occs.write(&occ, layout.occ_bytes);
            ranks.write(&new_rank[prs.word_rank[s]], sizeof(uint32_t));
            const std::vector<sym_t>* with_dollars = dollar_word(order[s]);

            for (uint64_t len = new_length(order[s]), from = 0; from < len;) {
                // the symbols [from, from + num) of the word of T^R
                const uint64_t num = std::min<uint64_t>(len - from, write_buffer_bytes / sizeof(sym_t));
                sym_t* dst = (sym_t*) text.append(num * sizeof(sym_t));

                if (with_dollars != nullptr) {
                    std::copy_n(with_dollars->data() + from, num, dst);
                } else {
                    const sym_t* src = word(order[s]) + len - from;
                    for (uint64_t i = 0; i < num; i++) dst[i] = *--src;
                }

                from += num;
            }

            const sym_t sep = separator;
            text.write(&sep, sizeof(sep));
        }

        if (t + 1 == p) starts.write(&word_start[D], layout.start_bytes);
        starts.flush();
        occs.flush();
        ranks.flush();
        text.flush();
    });

    // the phrase runs
    run_on_threads(threads, [&](uint64_t t, uint64_t p) {
        for (uint64_t u = t; u < num_parts; u += p) {
            const thread_phrases& runs = prs.phrases_of_thread[num_parts - 1 - u];
            if (runs.num_runs == 0) continue;
            write_reversed_ids(runs, buffered_output(out, layout.ids[u]));
            write_reversed_multi_runs(runs, buffered_output(out, layout.multi_runs[u]));
            write_reversed_copies(runs, buffered_output(out, layout.copies[u]));
        }
    });

    out.close();
}

// copies size bytes of the file, starting at an offset, to dst
inline void copy_from_file(direct_reader& in, uint64_t offset, uint64_t size, void* dst)
{
    for (uint64_t pos = 0; pos < size;) {
        const uint64_t num = std::min(size - pos, direct_reader::block);
        std::memcpy((uint8_t*) dst + pos, in.read(offset + pos, offset + pos + num), num);
        pos += num;
    }
}

template <typename sym_t>
inline parsing<sym_t> load_reversed_parsing(const std::string& path, uint16_t threads)
{
    direct_reader file(path);
    reversed_parsing_fields fields;
    if (file.size() < sizeof(fields)) throw std::runtime_error("pfp_rlbwt: cannot read " + path);
    copy_from_file(file, 0, sizeof(fields), &fields);
    const uint64_t D = fields.num_words;
    std::vector<reversed_part_fields> part_fields(fields.num_parts);
    copy_from_file(file, sizeof(fields), fields.num_parts * sizeof(reversed_part_fields), part_fields.data());
    const reversed_parsing_layout layout(fields, part_fields, sizeof(sym_t));

    // returns an array of size bytes, followed by padding bytes that are not initialized, read from the file
    auto read_array = [&](uint64_t offset, uint64_t size, uint64_t padding) {
        malloc_array_t<uint8_t> bytes = new_malloc_array<uint8_t>(size + padding);

        run_on_threads(threads, [&](uint64_t t, uint64_t p) {
            const uint64_t beg = (t * size) / p, end = ((t + 1) * size) / p;
            if (beg == end) return;
            direct_reader in(path);
            copy_from_file(in, offset + beg, end - beg, bytes.get() + beg);
        });

        return bytes;
    };

    parsing<sym_t> prs;
    prs.n = fields.n;
    prs.w = fields.w;
    prs.num_phrases = fields.num_phrases;
    prs.num_phrase_runs = fields.num_phrase_runs;
    prs.max_symbol = fields.max_symbol;
    prs.position_bytes = uint8_t(fields.position_bytes);
    prs.repeated_words.resize(fields.num_repeated_words);
    copy_from_file(file, layout.repeated_words, fields.num_repeated_words * sizeof(uint64_t), prs.repeated_words.data());

    dictionary<sym_t>& dict = prs.dict;
    dict.num_words = D;
    dict.size = fields.dictionary_size;
    dict.word_start = uint_array(read_array(layout.word_start, (D + 1) * layout.start_bytes, sizeof(uint64_t)), layout.start_bytes);
    dict.num_occ = uint_array(read_array(layout.num_occ, D * layout.occ_bytes, sizeof(uint64_t)), layout.occ_bytes);
    dict.text.reset((sym_t*) read_array(layout.text, dict.size * sizeof(sym_t), 0).release());
    prs.word_rank.reset((uint32_t*) read_array(layout.word_rank, D * sizeof(uint32_t), 0).release());
    prs.phrases_of_thread.resize(fields.num_parts);
    prs.continues.assign(fields.num_parts, 0);

    run_on_threads(threads, [&](uint64_t t, uint64_t p) {
        direct_reader in(path);

        for (uint64_t u = t; u < fields.num_parts; u += p) {
            const reversed_part_fields& part = part_fields[u];
            thread_phrases& runs = prs.phrases_of_thread[u];
            prs.continues[u] = char(part.continues);
            runs.num_runs = part.num_runs;
            runs.length = part.length;
            runs.last_copies = part.last_copies;
            uint64_t offset = layout.ids[u]; // the offset of the next id

            // reads num ids of width bytes each
            auto read_ids = [&](uint64_t num, uint8_t width) {
                while (num > 0) {
                    const uint64_t k = std::min(num, max_block_bytes / width);
                    malloc_array_t<uint8_t> bytes = new_malloc_array<uint8_t>(k * width + word_id_vector::long_bytes - width);
                    copy_from_file(in, offset, k * width, bytes.get());
                    runs.word_ids.append_block(std::move(bytes), k, width);
                    offset += k * width;
                    num -= k;
                }
            };

            read_ids(part.num_long_ids, word_id_vector::long_bytes);
            read_ids(part.num_runs - part.num_long_ids, word_id_vector::short_bytes);

            for (uint64_t i = 0; i < div_ceil(part.num_runs, runs_per_word); i++) {
                uint64_t word;
                std::memcpy(&word, in.read(layout.multi_runs[u] + i * sizeof(word),
                    layout.multi_runs[u] + (i + 1) * sizeof(word)), sizeof(word));
                runs.multi_runs.push_back(word);
            }

            for (uint64_t i = 0; i < part.copies_bytes; i++) runs.copies.push_back(in[layout.copies[u] + i]);
            runs.multi_runs.shrink_to_fit();
            runs.copies.shrink_to_fit();
        }
    });

    return prs;
}

} // namespace pfp_rlbwt

#endif // PFP_RLBWT_PFP_RLBWT_CONSTRUCTION_REVERSED_PARSING_TPP
