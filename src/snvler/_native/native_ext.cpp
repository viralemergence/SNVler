#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <limits>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include <unistd.h>
#include <zlib.h>

namespace {

// ---------------------------------------------------------------------------
// RAII helper for owned PyObject* references
// ---------------------------------------------------------------------------
struct PyRef {
    PyObject* ptr = nullptr;
    PyRef() = default;
    explicit PyRef(PyObject* p) : ptr(p) {}
    ~PyRef() { Py_XDECREF(ptr); }
    PyRef(const PyRef&) = delete;
    PyRef& operator=(const PyRef&) = delete;
    PyRef(PyRef&& other) noexcept : ptr(other.ptr) { other.ptr = nullptr; }
    PyRef& operator=(PyRef&& other) noexcept {
        if (this != &other) {
            Py_XDECREF(ptr);
            ptr = other.ptr;
            other.ptr = nullptr;
        }
        return *this;
    }
    PyObject* get() const { return ptr; }
    PyObject* release() {
        PyObject* tmp = ptr;
        ptr = nullptr;
        return tmp;
    }
    explicit operator bool() const { return ptr != nullptr; }
};

bool extract_utf8(PyObject* obj, std::string& out) {
    if (!PyUnicode_Check(obj)) {
        PyErr_SetString(PyExc_TypeError, "Expected a str object");
        return false;
    }
    Py_ssize_t len = 0;
    const char* s = PyUnicode_AsUTF8AndSize(obj, &len);
    if (!s) return false;
    out.assign(s, static_cast<size_t>(len));
    return true;
}

bool extract_fspath(PyObject* obj, std::string& out) {
    PyRef fs(PyOS_FSPath(obj));
    if (!fs) return false;
    if (PyUnicode_Check(fs.get())) {
        Py_ssize_t len = 0;
        const char* s = PyUnicode_AsUTF8AndSize(fs.get(), &len);
        if (!s) return false;
        out.assign(s, static_cast<size_t>(len));
        return true;
    }
    if (PyBytes_Check(fs.get())) {
        char* s = nullptr;
        Py_ssize_t len = 0;
        if (PyBytes_AsStringAndSize(fs.get(), &s, &len) < 0) return false;
        out.assign(s, static_cast<size_t>(len));
        return true;
    }
    PyErr_SetString(PyExc_TypeError, "Expected str, bytes, or os.PathLike");
    return false;
}

bool dict_set_steal(PyObject* dict, const char* key, PyObject* val) {
    if (!val) return false;
    int rc = PyDict_SetItemString(dict, key, val);
    Py_DECREF(val);
    return rc == 0;
}

// ---------------------------------------------------------------------------
// Compile-time lookup tables
// ---------------------------------------------------------------------------
constexpr std::array<int8_t, 256> make_base_to_idx() {
    std::array<int8_t, 256> t{};
    for (auto& v : t) v = -1;
    t['A'] = 0; t['a'] = 0;
    t['C'] = 1; t['c'] = 1;
    t['G'] = 2; t['g'] = 2;
    t['T'] = 3; t['t'] = 3;
    return t;
}

constexpr std::array<char, 256> make_base_to_upper() {
    std::array<char, 256> t{};
    for (auto& v : t) v = 0;
    t['A'] = 'A'; t['a'] = 'A';
    t['C'] = 'C'; t['c'] = 'C';
    t['G'] = 'G'; t['g'] = 'G';
    t['T'] = 'T'; t['t'] = 'T';
    return t;
}

constexpr std::array<int8_t, 256> BASE_TO_IDX = make_base_to_idx();
constexpr std::array<char, 256> BASE_TO_UPPER = make_base_to_upper();

// Bitmask: bit 0=A, bit 1=C, bit 2=G, bit 3=T
constexpr char IUPAC_TABLE[16] = {
    'N',  // 0000
    'A',  // 0001: A
    'C',  // 0010: C
    'M',  // 0011: A/C
    'G',  // 0100: G
    'R',  // 0101: A/G
    'S',  // 0110: C/G
    'V',  // 0111: A/C/G
    'T',  // 1000: T
    'W',  // 1001: A/T
    'Y',  // 1010: C/T
    'H',  // 1011: A/C/T
    'K',  // 1100: G/T
    'D',  // 1101: A/G/T
    'B',  // 1110: C/G/T
    'N'   // 1111: A/C/G/T
};

// Phred+33 error probability table (initialized once)
const std::array<double, 256>& phred_err_table() {
    static const std::array<double, 256> table = []() {
        std::array<double, 256> t{};
        for (int c = 0; c < 256; ++c) {
            int q = c - 33;
            if (q < 0) q = 0;
            if (q > 93) q = 93;
            t[static_cast<size_t>(c)] = std::pow(10.0, -static_cast<double>(q) / 10.0);
        }
        return t;
    }();
    return table;
}

// ---------------------------------------------------------------------------
// Buffered POSIX fd line reader (never closes fd)
// ---------------------------------------------------------------------------
class FdLineReader {
public:
    static constexpr size_t BUF_CAP = 262144;  // 256 KiB

    explicit FdLineReader(int fd) : fd_(fd), buf_(BUF_CAP) {}

    bool next_line(std::string_view& out, int& err_no) {
        if (eof_) return false;
        scratch_.clear();

        while (true) {
            if (pos_ < end_) {
                const char* base = buf_.data() + pos_;
                size_t avail = end_ - pos_;
                const void* nl = std::memchr(base, '\n', avail);
                if (nl != nullptr) {
                    size_t chunk_len = static_cast<size_t>(static_cast<const char*>(nl) - base);
                    pos_ += chunk_len + 1;
                    if (scratch_.empty()) {
                        if (chunk_len > 0 && base[chunk_len - 1] == '\r') {
                            --chunk_len;
                        }
                        out = std::string_view(base, chunk_len);
                    } else {
                        scratch_.append(base, chunk_len);
                        if (!scratch_.empty() && scratch_.back() == '\r') {
                            scratch_.pop_back();
                        }
                        out = std::string_view(scratch_.data(), scratch_.size());
                    }
                    return true;
                }
                scratch_.append(base, avail);
                pos_ = end_;
            }

            ssize_t n = 0;
            do {
                n = ::read(fd_, buf_.data(), BUF_CAP);
            } while (n < 0 && errno == EINTR);

            if (n < 0) {
                err_no = errno;
                return false;
            }
            if (n == 0) {
                eof_ = true;
                if (!scratch_.empty()) {
                    if (scratch_.back() == '\r') scratch_.pop_back();
                    out = std::string_view(scratch_.data(), scratch_.size());
                    return true;
                }
                return false;
            }
            pos_ = 0;
            end_ = static_cast<size_t>(n);
        }
    }

private:
    int fd_;
    std::vector<char> buf_;
    size_t pos_ = 0;
    size_t end_ = 0;
    bool eof_ = false;
    std::string scratch_;
};

// ---------------------------------------------------------------------------
// Buffered POSIX fd writer (never closes fd)
// ---------------------------------------------------------------------------
class FdWriter {
public:
    static constexpr size_t BUF_CAP = 262144;  // 256 KiB

    explicit FdWriter(int fd) : fd_(fd), buf_(BUF_CAP) {}

    bool write_bytes(const char* data, size_t len, int& err_no) {
        if (len == 0) return true;
        if (len <= BUF_CAP - used_) {
            std::memcpy(buf_.data() + used_, data, len);
            used_ += len;
            return true;
        }
        if (!flush(err_no)) return false;
        if (len >= BUF_CAP) {
            return write_all(data, len, err_no);
        }
        std::memcpy(buf_.data(), data, len);
        used_ = len;
        return true;
    }

    bool write_sv(std::string_view sv, int& err_no) {
        return write_bytes(sv.data(), sv.size(), err_no);
    }

    bool write_char(char c, int& err_no) {
        if (used_ == BUF_CAP) {
            if (!flush(err_no)) return false;
        }
        buf_[used_++] = c;
        return true;
    }

    bool write_u64(uint64_t v, int& err_no) {
        char tmp[24];
        char* p = tmp + sizeof(tmp);
        do {
            *--p = static_cast<char>('0' + (v % 10));
            v /= 10;
        } while (v != 0);
        return write_bytes(p, static_cast<size_t>((tmp + sizeof(tmp)) - p), err_no);
    }

    bool flush(int& err_no) {
        if (used_ == 0) return true;
        bool ok = write_all(buf_.data(), used_, err_no);
        used_ = 0;
        return ok;
    }

private:
    bool write_all(const char* data, size_t len, int& err_no) {
        size_t off = 0;
        while (off < len) {
            ssize_t n = 0;
            do {
                n = ::write(fd_, data + off, len - off);
            } while (n < 0 && errno == EINTR);
            if (n < 0) {
                err_no = errno;
                return false;
            }
            if (n == 0) {
                err_no = EIO;
                return false;
            }
            off += static_cast<size_t>(n);
        }
        return true;
    }

    int fd_;
    std::vector<char> buf_;
    size_t used_ = 0;
};

// ---------------------------------------------------------------------------
// Buffered zlib line reader (transparently reads plain or .gz files)
// ---------------------------------------------------------------------------
class GzLineReader {
public:
    static constexpr size_t BUF_CAP = 262144;  // 256 KiB

    explicit GzLineReader(gzFile gz) : gz_(gz), buf_(BUF_CAP) {}

    bool next_line(std::string_view& out, int& err_no, std::string& err_msg) {
        if (eof_) return false;
        scratch_.clear();

        while (true) {
            if (pos_ < end_) {
                const char* base = buf_.data() + pos_;
                size_t avail = end_ - pos_;
                const void* nl = std::memchr(base, '\n', avail);
                if (nl != nullptr) {
                    size_t chunk_len = static_cast<size_t>(static_cast<const char*>(nl) - base);
                    pos_ += chunk_len + 1;
                    if (scratch_.empty()) {
                        if (chunk_len > 0 && base[chunk_len - 1] == '\r') {
                            --chunk_len;
                        }
                        out = std::string_view(base, chunk_len);
                    } else {
                        scratch_.append(base, chunk_len);
                        if (!scratch_.empty() && scratch_.back() == '\r') {
                            scratch_.pop_back();
                        }
                        out = std::string_view(scratch_.data(), scratch_.size());
                    }
                    return true;
                }
                scratch_.append(base, avail);
                pos_ = end_;
            }

            int n = gzread(gz_, buf_.data(), static_cast<unsigned int>(BUF_CAP));
            if (n < 0) {
                int zerr = 0;
                const char* zmsg = gzerror(gz_, &zerr);
                err_no = (zerr == Z_ERRNO) ? errno : EIO;
                err_msg = zmsg ? zmsg : "zlib read error";
                return false;
            }
            if (n == 0) {
                eof_ = true;
                if (!scratch_.empty()) {
                    if (scratch_.back() == '\r') scratch_.pop_back();
                    out = std::string_view(scratch_.data(), scratch_.size());
                    return true;
                }
                return false;
            }
            pos_ = 0;
            end_ = static_cast<size_t>(n);
        }
    }

private:
    gzFile gz_;
    std::vector<char> buf_;
    size_t pos_ = 0;
    size_t end_ = 0;
    bool eof_ = false;
    std::string scratch_;
};

// ---------------------------------------------------------------------------
// Fast integer parsing from string_view
// ---------------------------------------------------------------------------
inline bool parse_u64(std::string_view sv, uint64_t& out) {
    if (sv.empty()) return false;
    uint64_t val = 0;
    for (char c : sv) {
        if (c < '0' || c > '9') return false;
        val = val * 10 + static_cast<uint64_t>(c - '0');
    }
    out = val;
    return true;
}

inline bool ends_with_gz(std::string_view path) {
    if (path.size() < 3) return false;
    char a = path[path.size() - 3];
    char b = path[path.size() - 2];
    char c = path[path.size() - 1];
    return a == '.' && (b == 'g' || b == 'G') && (c == 'z' || c == 'Z');
}

// ---------------------------------------------------------------------------
// Data structures for stream_assemble
// ---------------------------------------------------------------------------
struct PrimerEntry {
    int64_t start;
    int64_t end;
    size_t global_idx;
};

struct PileupPos {
    uint32_t cnt[5];    // 0:A, 1:C, 2:G, 3:T, 4:Del
    uint32_t raw_depth;
};

struct CigarOp {
    uint32_t len;
    char op;
};

struct SegmentState {
    std::string name;
    std::string contig;
    std::string consensus_path;
    uint32_t ref_length = 0;

    std::vector<PrimerEntry> left_primers;
    std::vector<PrimerEntry> right_primers;
    int64_t max_left_len = 0;
    int64_t max_right_len = 0;
    bool has_primers = false;

    std::vector<PileupPos> pileup;
    std::vector<int32_t> ins_slot;
    std::vector<std::vector<std::pair<std::string, uint32_t>>> ins_buckets;

    uint64_t mapped_reads = 0;
    uint64_t trimmed_reads = 0;
    uint64_t reads_with_primers = 0;
    uint64_t reads_without_primers = 0;
    uint64_t dropped_short_reads = 0;

    double mean_depth = 0.0;
    double breadth_1x = 0.0;
    double breadth_min_depth = 0.0;
    uint64_t consensus_length = 0;
    uint64_t non_n_bases = 0;
    double percent_non_n = 0.0;
    double percentage_mapped = 0.0;
};

inline void add_insertion(SegmentState& seg, uint32_t anchor, const char* ins_seq, uint32_t ins_len) {
    int32_t slot = seg.ins_slot[anchor];
    if (slot < 0) {
        slot = static_cast<int32_t>(seg.ins_buckets.size());
        seg.ins_slot[anchor] = slot;
        seg.ins_buckets.emplace_back();
        seg.ins_buckets.back().emplace_back(std::string(ins_seq, ins_len), 1u);
        return;
    }
    auto& bucket = seg.ins_buckets[static_cast<size_t>(slot)];
    for (size_t i = 0; i < bucket.size(); ++i) {
        if (bucket[i].first.size() == ins_len &&
            std::memcmp(bucket[i].first.data(), ins_seq, ins_len) == 0) {
            uint32_t new_cnt = ++bucket[i].second;
            // Keep dominant insertion near front for O(1) hit rate
            if (i > 0 && new_cnt > bucket[i - 1].second) {
                std::swap(bucket[i], bucket[i - 1]);
            }
            return;
        }
    }
    bucket.emplace_back(std::string(ins_seq, ins_len), 1u);
}

constexpr int64_t PRIMER_OVERHANG_TOL = 10;

inline int32_t find_best_left_primer(
    const SegmentState& seg, int64_t ref_start, int64_t ref_end, int64_t& best_end
) {
    const auto& vec = seg.left_primers;
    if (vec.empty()) return -1;
    int32_t best_idx = -1;
    best_end = -1;

    if (vec.size() <= 64) {
        for (size_t i = 0; i < vec.size(); ++i) {
            const auto& p = vec[i];
            if (p.start > ref_start) break;
            if (ref_start < p.end) {
                if (p.end > best_end) {
                    best_end = p.end;
                    best_idx = static_cast<int32_t>(i);
                }
            }
        }
        if (best_idx >= 0) return best_idx;

        // Small 5' overhang fallback (<= PRIMER_OVERHANG_TOL bp before primer start)
        int64_t best_dist = PRIMER_OVERHANG_TOL + 1;
        for (size_t i = 0; i < vec.size(); ++i) {
            const auto& p = vec[i];
            if (p.start <= ref_start) continue;
            const int64_t dist = p.start - ref_start;
            if (dist > PRIMER_OVERHANG_TOL) break;
            if (ref_end > p.end) {
                if (dist < best_dist || (dist == best_dist && p.end > best_end)) {
                    best_dist = dist;
                    best_end = p.end;
                    best_idx = static_cast<int32_t>(i);
                }
            }
        }
        return best_idx;
    }

    auto upper = std::upper_bound(
        vec.begin(), vec.end(), ref_start,
        [](int64_t pos, const PrimerEntry& p) { return pos < p.start; });
    size_t hi = static_cast<size_t>(upper - vec.begin());
    const int64_t min_start = ref_start - seg.max_left_len;
    size_t lo = hi;
    while (lo > 0 && vec[lo - 1].start > min_start) {
        --lo;
    }
    for (size_t i = lo; i < hi; ++i) {
        const auto& p = vec[i];
        if (p.start <= ref_start && ref_start < p.end) {
            if (p.end > best_end) {
                best_end = p.end;
                best_idx = static_cast<int32_t>(i);
            }
        }
    }
    if (best_idx >= 0) return best_idx;

    int64_t best_dist = PRIMER_OVERHANG_TOL + 1;
    for (size_t i = hi; i < vec.size(); ++i) {
        const auto& p = vec[i];
        const int64_t dist = p.start - ref_start;
        if (dist > PRIMER_OVERHANG_TOL) break;
        if (ref_end > p.end) {
            if (dist < best_dist || (dist == best_dist && p.end > best_end)) {
                best_dist = dist;
                best_end = p.end;
                best_idx = static_cast<int32_t>(i);
            }
        }
    }
    return best_idx;
}

inline int32_t find_best_right_primer(
    const SegmentState& seg, int64_t ref_start, int64_t ref_end, int64_t& best_start
) {
    const auto& vec = seg.right_primers;
    if (vec.empty()) return -1;
    const int64_t last_pos = ref_end - 1;
    int32_t best_idx = -1;
    best_start = std::numeric_limits<int64_t>::max();

    if (vec.size() <= 64) {
        for (size_t i = 0; i < vec.size(); ++i) {
            const auto& p = vec[i];
            if (p.start > last_pos) break;
            if (last_pos < p.end) {
                if (p.start < best_start) {
                    best_start = p.start;
                    best_idx = static_cast<int32_t>(i);
                }
            }
        }
        if (best_idx >= 0) return best_idx;

        // Small 3' overhang fallback (<= PRIMER_OVERHANG_TOL bp past primer end)
        int64_t best_dist = PRIMER_OVERHANG_TOL + 1;
        for (size_t i = 0; i < vec.size(); ++i) {
            const auto& p = vec[i];
            if (p.start >= ref_end) break;
            if (p.end < ref_end && ref_start < p.start) {
                const int64_t dist = ref_end - p.end;
                if (dist <= PRIMER_OVERHANG_TOL) {
                    if (dist < best_dist || (dist == best_dist && p.start < best_start)) {
                        best_dist = dist;
                        best_start = p.start;
                        best_idx = static_cast<int32_t>(i);
                    }
                }
            }
        }
        return best_idx;
    }

    auto upper = std::upper_bound(
        vec.begin(), vec.end(), last_pos,
        [](int64_t pos, const PrimerEntry& p) { return pos < p.start; });
    size_t hi = static_cast<size_t>(upper - vec.begin());
    const int64_t min_start = last_pos - seg.max_right_len;
    size_t lo = hi;
    while (lo > 0 && vec[lo - 1].start > min_start) {
        --lo;
    }
    for (size_t i = lo; i < hi; ++i) {
        const auto& p = vec[i];
        if (p.start <= last_pos && last_pos < p.end) {
            if (p.start < best_start) {
                best_start = p.start;
                best_idx = static_cast<int32_t>(i);
            }
        }
    }
    if (best_idx >= 0) return best_idx;

    const int64_t min_overhang_start = ref_end - PRIMER_OVERHANG_TOL - seg.max_right_len;
    size_t lo_oh = lo;
    while (lo_oh > 0 && vec[lo_oh - 1].start >= min_overhang_start) {
        --lo_oh;
    }
    int64_t best_dist = PRIMER_OVERHANG_TOL + 1;
    for (size_t i = lo_oh; i < hi; ++i) {
        const auto& p = vec[i];
        if (p.end < ref_end && ref_start < p.start) {
            const int64_t dist = ref_end - p.end;
            if (dist <= PRIMER_OVERHANG_TOL) {
                if (dist < best_dist || (dist == best_dist && p.start < best_start)) {
                    best_dist = dist;
                    best_start = p.start;
                    best_idx = static_cast<int32_t>(i);
                }
            }
        }
    }
    return best_idx;
}

inline void push_cigar_op(std::vector<CigarOp>& ops, uint32_t len, char op) {
    if (len == 0) return;
    if (!ops.empty() && ops.back().op == op) {
        ops.back().len += len;
    } else {
        ops.push_back({len, op});
    }
}

bool write_trimmed_sam_record(
    FdWriter& writer,
    std::string_view line,
    const char* pos_field_start,
    const char* rnext_field_start,
    std::string_view mapq_sv,
    const std::vector<CigarOp>& cigar_ops,
    int64_t ref_start,
    int64_t ref_end,
    int64_t trim_left,
    int64_t trim_right,
    std::vector<CigarOp>& mid_ops,
    int& err_no
) {
    // Fast path: no aligned bases trimmed
    if (trim_left <= ref_start && trim_right >= ref_end) {
        if (!writer.write_sv(line, err_no)) return false;
        return writer.write_char('\n', err_no);
    }

    mid_ops.clear();
    uint32_t lead_H = 0;
    uint32_t trail_H = 0;
    uint32_t left_S = 0;
    uint32_t right_S = 0;
    bool seen_kept_match = false;
    int64_t new_ref_start = -1;
    int64_t r = ref_start;

    const size_t n_ops = cigar_ops.size();
    for (size_t i = 0; i < n_ops; ++i) {
        const uint32_t len = cigar_ops[i].len;
        const char op = cigar_ops[i].op;
        switch (op) {
            case 'H':
                if (i == 0 && !seen_kept_match && left_S == 0) {
                    lead_H += len;
                } else {
                    trail_H += len;
                }
                break;
            case 'S':
                if (!seen_kept_match) {
                    left_S += len;
                } else {
                    right_S += len;
                }
                break;
            case 'M':
            case '=':
            case 'X': {
                const int64_t r_end = r + len;
                if (r < trim_left) {
                    const int64_t before = std::min(r_end, trim_left) - r;
                    left_S += static_cast<uint32_t>(before);
                }
                const int64_t lo = std::max(r, trim_left);
                const int64_t hi = std::min(r_end, trim_right);
                if (hi > lo) {
                    if (!seen_kept_match) {
                        seen_kept_match = true;
                        new_ref_start = lo;
                    }
                    push_cigar_op(mid_ops, static_cast<uint32_t>(hi - lo), op);
                }
                if (r_end > trim_right) {
                    const int64_t after = r_end - std::max(r, trim_right);
                    right_S += static_cast<uint32_t>(after);
                }
                r = r_end;
                break;
            }
            case 'I':
                if (r <= trim_left || !seen_kept_match) {
                    left_S += len;
                } else if (r >= trim_right) {
                    right_S += len;
                } else {
                    push_cigar_op(mid_ops, len, 'I');
                }
                break;
            case 'D':
            case 'N': {
                const int64_t r_end = r + len;
                if (seen_kept_match && r < trim_right) {
                    const int64_t hi = std::min(r_end, trim_right);
                    if (hi > r) {
                        push_cigar_op(mid_ops, static_cast<uint32_t>(hi - r), op);
                    }
                }
                r = r_end;
                break;
            }
            case 'P':
                if (seen_kept_match && r < trim_right) {
                    push_cigar_op(mid_ops, len, 'P');
                }
                break;
            default:
                break;
        }
    }

    // Strip any trailing non-match ops (D/N/P/I) after last kept M/=/X
    while (!mid_ops.empty()) {
        char bk = mid_ops.back().op;
        if (bk == 'M' || bk == '=' || bk == 'X') break;
        if (bk == 'I') {
            right_S += mid_ops.back().len;
        }
        mid_ops.pop_back();
    }

    if (mid_ops.empty() || new_ref_start < 0) {
        return true;  // Nothing aligned remained; skip writing invalid record
    }

    // Prefix: QNAME\tFLAG\tRNAME\t
    const size_t prefix_len = static_cast<size_t>(pos_field_start - line.data());
    if (!writer.write_bytes(line.data(), prefix_len, err_no)) return false;
    // POS (1-based)
    if (!writer.write_u64(static_cast<uint64_t>(new_ref_start + 1), err_no)) return false;
    if (!writer.write_char('\t', err_no)) return false;
    // MAPQ
    if (!writer.write_sv(mapq_sv, err_no)) return false;
    if (!writer.write_char('\t', err_no)) return false;
    // New CIGAR
    if (lead_H > 0) {
        if (!writer.write_u64(lead_H, err_no) || !writer.write_char('H', err_no)) return false;
    }
    if (left_S > 0) {
        if (!writer.write_u64(left_S, err_no) || !writer.write_char('S', err_no)) return false;
    }
    for (const auto& op : mid_ops) {
        if (!writer.write_u64(op.len, err_no) || !writer.write_char(op.op, err_no)) return false;
    }
    if (right_S > 0) {
        if (!writer.write_u64(right_S, err_no) || !writer.write_char('S', err_no)) return false;
    }
    if (trail_H > 0) {
        if (!writer.write_u64(trail_H, err_no) || !writer.write_char('H', err_no)) return false;
    }
    // Suffix: \tRNEXT\tPNEXT\tTLEN\tSEQ\tQUAL[\toptional tags]
    const size_t suffix_len = static_cast<size_t>((line.data() + line.size()) - rnext_field_start);
    if (!writer.write_char('\t', err_no)) return false;
    if (!writer.write_bytes(rnext_field_start, suffix_len, err_no)) return false;
    return writer.write_char('\n', err_no);
}

// ---------------------------------------------------------------------------
// 1. stream_assemble(...)
// ---------------------------------------------------------------------------
PyObject* py_stream_assemble(PyObject* /*self*/, PyObject* args, PyObject* kwargs) {
    static const char* kwlist[] = {
        "sam_fd",
        "references",
        "primers",
        "consensus_paths",
        "sample_name",
        "min_depth",
        "min_freq",
        "min_indel_freq",
        "min_qual",
        "min_mapq",
        "max_depth",
        "min_trimmed_len",
        "include_reads_without_primers",
        "skip_masking",
        "sam_out_fd",
        nullptr
    };

    int sam_fd = -1;
    PyObject* py_refs = nullptr;
    PyObject* py_primers = nullptr;
    PyObject* py_consensus_paths = nullptr;
    const char* sample_name_c = nullptr;
    Py_ssize_t sample_name_len = 0;

    int min_depth = 5;
    double min_freq = 0.6;
    double min_indel_freq = 0.6;
    int min_qual = 10;
    int min_mapq = 0;
    int max_depth = 100000;
    int min_trimmed_len = 30;
    int include_reads_without_primers = 1;
    int skip_masking = 0;
    int sam_out_fd = -1;

    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "iOOOs#|idddiiippi",
            const_cast<char**>(kwlist),
            &sam_fd, &py_refs, &py_primers, &py_consensus_paths,
            &sample_name_c, &sample_name_len,
            &min_depth, &min_freq, &min_indel_freq,
            &min_qual, &min_mapq, &max_depth, &min_trimmed_len,
            &include_reads_without_primers, &skip_masking, &sam_out_fd)) {
        return nullptr;
    }

    if (sam_fd < 0) {
        PyErr_SetString(PyExc_ValueError, "sam_fd must be a valid non-negative file descriptor");
        return nullptr;
    }
    if (min_depth < 0) min_depth = 0;
    if (min_qual < 0) min_qual = 0;
    if (min_mapq < 0) min_mapq = 0;
    if (min_trimmed_len < 0) min_trimmed_len = 0;
    if (min_freq < 0.0 || min_freq > 1.0) {
        PyErr_SetString(PyExc_ValueError, "min_freq must be in [0.0, 1.0]");
        return nullptr;
    }
    if (min_indel_freq < 0.0 || min_indel_freq > 1.0) {
        PyErr_SetString(PyExc_ValueError, "min_indel_freq must be in [0.0, 1.0]");
        return nullptr;
    }

    const std::string sample_name(sample_name_c, static_cast<size_t>(sample_name_len));

    // Parse consensus_paths dict: {segment_name: path}
    std::unordered_map<std::string, std::string> consensus_path_map;
    if (py_consensus_paths != Py_None) {
        if (!PyDict_Check(py_consensus_paths)) {
            PyErr_SetString(PyExc_TypeError, "consensus_paths must be a dict");
            return nullptr;
        }
        PyObject* key = nullptr;
        PyObject* val = nullptr;
        Py_ssize_t pos = 0;
        while (PyDict_Next(py_consensus_paths, &pos, &key, &val)) {
            std::string k_str, v_str;
            if (!extract_utf8(key, k_str)) return nullptr;
            if (val != Py_None) {
                if (!extract_fspath(val, v_str)) return nullptr;
                consensus_path_map[std::move(k_str)] = std::move(v_str);
            }
        }
    }

    // Parse references: [(segment_name, contig_id, ref_seq_upper), ...]
    PyRef refs_seq(PySequence_Fast(py_refs, "references must be a sequence"));
    if (!refs_seq) return nullptr;
    const Py_ssize_t n_refs = PySequence_Fast_GET_SIZE(refs_seq.get());
    std::vector<SegmentState> segments;
    segments.reserve(static_cast<size_t>(n_refs));

    for (Py_ssize_t i = 0; i < n_refs; ++i) {
        PyObject* item = PySequence_Fast_GET_ITEM(refs_seq.get(), i);
        PyRef tup(PySequence_Fast(item, "each reference entry must be a 3-tuple"));
        if (!tup) return nullptr;
        if (PySequence_Fast_GET_SIZE(tup.get()) != 3) {
            PyErr_SetString(PyExc_ValueError, "each reference entry must be (segment_name, contig_id, ref_seq)");
            return nullptr;
        }
        SegmentState seg;
        std::string ref_seq;
        if (!extract_utf8(PySequence_Fast_GET_ITEM(tup.get(), 0), seg.name)) return nullptr;
        if (!extract_utf8(PySequence_Fast_GET_ITEM(tup.get(), 1), seg.contig)) return nullptr;
        if (!extract_utf8(PySequence_Fast_GET_ITEM(tup.get(), 2), ref_seq)) return nullptr;
        seg.ref_length = static_cast<uint32_t>(ref_seq.size());
        auto it = consensus_path_map.find(seg.name);
        if (it != consensus_path_map.end()) {
            seg.consensus_path = it->second;
        }
        segments.push_back(std::move(seg));
    }

    // Map contig_id -> segment index (stable after segments stops growing)
    std::unordered_map<std::string_view, size_t> contig_to_idx;
    contig_to_idx.reserve(segments.size() * 2 + 1);
    for (size_t i = 0; i < segments.size(); ++i) {
        contig_to_idx.emplace(std::string_view(segments[i].contig), i);
    }

    // Parse primers: [(contig_id, start_0based, end_0based, name, strand), ...]
    std::vector<uint64_t> primer_counts;
    if (py_primers != Py_None) {
        PyRef primers_seq(PySequence_Fast(py_primers, "primers must be a sequence"));
        if (!primers_seq) return nullptr;
        const Py_ssize_t n_primers = PySequence_Fast_GET_SIZE(primers_seq.get());
        primer_counts.reserve(static_cast<size_t>(n_primers));

        for (Py_ssize_t i = 0; i < n_primers; ++i) {
            PyObject* item = PySequence_Fast_GET_ITEM(primers_seq.get(), i);
            PyRef tup(PySequence_Fast(item, "each primer entry must be a 5-tuple"));
            if (!tup) return nullptr;
            if (PySequence_Fast_GET_SIZE(tup.get()) != 5) {
                PyErr_SetString(PyExc_ValueError, "each primer entry must be (contig_id, start, end, name, strand)");
                return nullptr;
            }
            std::string p_contig, p_strand;
            if (!extract_utf8(PySequence_Fast_GET_ITEM(tup.get(), 0), p_contig)) return nullptr;
            long long p_start = PyLong_AsLongLong(PySequence_Fast_GET_ITEM(tup.get(), 1));
            if (p_start == -1 && PyErr_Occurred()) return nullptr;
            long long p_end = PyLong_AsLongLong(PySequence_Fast_GET_ITEM(tup.get(), 2));
            if (p_end == -1 && PyErr_Occurred()) return nullptr;
            if (!extract_utf8(PySequence_Fast_GET_ITEM(tup.get(), 4), p_strand)) return nullptr;

            size_t global_idx = primer_counts.size();
            primer_counts.push_back(0);

            if (p_end <= p_start) continue;
            auto seg_it = contig_to_idx.find(std::string_view(p_contig));
            if (seg_it == contig_to_idx.end()) continue;

            SegmentState& seg = segments[seg_it->second];
            int64_t plen = static_cast<int64_t>(p_end - p_start);
            if (!p_strand.empty() && p_strand[0] == '+') {
                seg.left_primers.push_back({static_cast<int64_t>(p_start), static_cast<int64_t>(p_end), global_idx});
                if (plen > seg.max_left_len) seg.max_left_len = plen;
                seg.has_primers = true;
            } else if (!p_strand.empty() && p_strand[0] == '-') {
                seg.right_primers.push_back({static_cast<int64_t>(p_start), static_cast<int64_t>(p_end), global_idx});
                if (plen > seg.max_right_len) seg.max_right_len = plen;
                seg.has_primers = true;
            }
        }
    }

    uint64_t total_primary_reads = 0;
    uint64_t unmapped_reads = 0;
    int io_errno = 0;
    std::string err_msg;
    bool ok = true;

    // -----------------------------------------------------------------------
    // Release Python GIL for all I/O, parsing, trimming, pileup, consensus
    // -----------------------------------------------------------------------
    Py_BEGIN_ALLOW_THREADS
    try {
        // Sort primers by (start, global_idx) and allocate flat pileup arrays
        for (auto& seg : segments) {
            auto cmp = [](const PrimerEntry& a, const PrimerEntry& b) {
                if (a.start != b.start) return a.start < b.start;
                return a.global_idx < b.global_idx;
            };
            std::sort(seg.left_primers.begin(), seg.left_primers.end(), cmp);
            std::sort(seg.right_primers.begin(), seg.right_primers.end(), cmp);
            seg.pileup.assign(seg.ref_length, PileupPos{{0, 0, 0, 0, 0}, 0});
            seg.ins_slot.assign(seg.ref_length, -1);
        }

        const uint32_t depth_cap = (max_depth > 0)
            ? static_cast<uint32_t>(max_depth)
            : std::numeric_limits<uint32_t>::max();
        const uint32_t min_depth_u = static_cast<uint32_t>(min_depth);
        const uint32_t min_trimmed_u = static_cast<uint32_t>(min_trimmed_len);
        const bool do_sam_out = (sam_out_fd >= 0);

        FdLineReader reader(sam_fd);
        FdWriter writer(sam_out_fd);
        std::vector<CigarOp> cigar_ops;
        cigar_ops.reserve(128);
        std::vector<CigarOp> mid_ops;
        mid_ops.reserve(128);

        std::string_view line;
        while (reader.next_line(line, io_errno)) {
            if (line.empty()) continue;

            // SAM header lines
            if (line[0] == '@') {
                if (do_sam_out) {
                    if (!writer.write_sv(line, io_errno) || !writer.write_char('\n', io_errno)) {
                        ok = false;
                        err_msg = "Failed writing SAM header to sam_out_fd";
                        break;
                    }
                }
                continue;
            }

            // Fast tab-delimited split of mandatory fields 0..10
            const char* p = line.data();
            const char* const end = p + line.size();

            // Field 0: QNAME
            const char* tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
            if (!tab) continue;
            p = tab + 1;

            // Field 1: FLAG
            tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
            if (!tab) continue;
            uint64_t flag = 0;
            if (!parse_u64(std::string_view(p, static_cast<size_t>(tab - p)), flag)) continue;
            p = tab + 1;

            // Skip secondary (0x100), QC-fail (0x200), duplicate (0x400), supplementary (0x800)
            if (flag & 0xF00ULL) continue;

            ++total_primary_reads;

            // Unmapped primary read (0x4)
            if (flag & 0x4ULL) {
                ++unmapped_reads;
                continue;
            }

            // Field 2: RNAME
            tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
            if (!tab) continue;
            std::string_view rname(p, static_cast<size_t>(tab - p));
            p = tab + 1;

            auto seg_it = contig_to_idx.find(rname);
            if (seg_it == contig_to_idx.end()) {
                continue;  // Mapped to unknown contig; counted in total_primary_reads only
            }
            SegmentState& seg = segments[seg_it->second];
            ++seg.mapped_reads;

            // Field 3: POS (1-based)
            const char* pos_field_start = p;
            tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
            if (!tab) continue;
            uint64_t pos_1based = 0;
            if (!parse_u64(std::string_view(p, static_cast<size_t>(tab - p)), pos_1based) || pos_1based == 0) {
                continue;
            }
            p = tab + 1;

            // Field 4: MAPQ
            tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
            if (!tab) continue;
            std::string_view mapq_sv(p, static_cast<size_t>(tab - p));
            uint64_t mapq = 0;
            if (!parse_u64(mapq_sv, mapq)) continue;
            if (mapq < static_cast<uint64_t>(min_mapq)) continue;
            p = tab + 1;

            // Field 5: CIGAR
            tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
            if (!tab) continue;
            std::string_view cigar_sv(p, static_cast<size_t>(tab - p));
            if (cigar_sv.empty() || (cigar_sv.size() == 1 && cigar_sv[0] == '*')) continue;
            p = tab + 1;

            // Fields 6, 7, 8: RNEXT, PNEXT, TLEN
            const char* rnext_field_start = p;
            for (int skip = 0; skip < 3; ++skip) {
                tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
                if (!tab) { p = nullptr; break; }
                p = tab + 1;
            }
            if (!p) continue;

            // Field 9: SEQ
            tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
            if (!tab) continue;
            std::string_view seq_sv(p, static_cast<size_t>(tab - p));
            if (seq_sv.empty() || (seq_sv.size() == 1 && seq_sv[0] == '*')) continue;
            p = tab + 1;

            // Field 10: QUAL (until next tab or end of line)
            tab = static_cast<const char*>(std::memchr(p, '\t', static_cast<size_t>(end - p)));
            std::string_view qual_sv = tab
                ? std::string_view(p, static_cast<size_t>(tab - p))
                : std::string_view(p, static_cast<size_t>(end - p));

            // Parse CIGAR once and compute ref_span & query_span
            cigar_ops.clear();
            int64_t ref_span = 0;
            size_t query_span = 0;
            uint32_t cur_len = 0;
            bool cigar_valid = true;
            for (char c : cigar_sv) {
                if (c >= '0' && c <= '9') {
                    cur_len = cur_len * 10u + static_cast<uint32_t>(c - '0');
                } else {
                    if (cur_len == 0) {
                        cigar_valid = false;
                        break;
                    }
                    cigar_ops.push_back({cur_len, c});
                    switch (c) {
                        case 'M': case '=': case 'X':
                            ref_span += cur_len;
                            query_span += cur_len;
                            break;
                        case 'I': case 'S':
                            query_span += cur_len;
                            break;
                        case 'D': case 'N':
                            ref_span += cur_len;
                            break;
                        case 'H': case 'P':
                            break;
                        default:
                            cigar_valid = false;
                            break;
                    }
                    cur_len = 0;
                    if (!cigar_valid) break;
                }
            }
            if (!cigar_valid || cur_len != 0 || ref_span <= 0 || query_span != seq_sv.size()) {
                continue;
            }

            const int64_t ref_start = static_cast<int64_t>(pos_1based - 1);
            const int64_t ref_end = ref_start + ref_span;
            int64_t trim_left = ref_start;
            int64_t trim_right = ref_end;

            // Amplicon primer trimming
            if (!skip_masking && seg.has_primers) {
                int64_t best_left_end = -1;
                int32_t left_idx = find_best_left_primer(seg, ref_start, ref_end, best_left_end);
                int64_t best_right_start = std::numeric_limits<int64_t>::max();
                int32_t right_idx = find_best_right_primer(seg, ref_start, ref_end, best_right_start);

                bool matched_primer = false;
                if (left_idx >= 0) {
                    matched_primer = true;
                    if (best_left_end > trim_left) trim_left = best_left_end;
                    ++primer_counts[seg.left_primers[static_cast<size_t>(left_idx)].global_idx];
                }
                if (right_idx >= 0) {
                    matched_primer = true;
                    if (best_right_start < trim_right) trim_right = best_right_start;
                    ++primer_counts[seg.right_primers[static_cast<size_t>(right_idx)].global_idx];
                }
                if (matched_primer) {
                    ++seg.reads_with_primers;
                } else {
                    ++seg.reads_without_primers;
                    if (!include_reads_without_primers) continue;
                }
            }

            // Count remaining aligned query bases inside [trim_left, trim_right)
            uint32_t remaining_bases = 0;
            if (trim_left < trim_right) {
                int64_t r = ref_start;
                for (const auto& op : cigar_ops) {
                    switch (op.op) {
                        case 'M': case '=': case 'X': {
                            const int64_t r_end = r + op.len;
                            const int64_t lo = std::max(r, trim_left);
                            const int64_t hi = std::min(r_end, trim_right);
                            if (hi > lo) {
                                remaining_bases += static_cast<uint32_t>(hi - lo);
                            }
                            r = r_end;
                            break;
                        }
                        case 'I': {
                            const int64_t anchor = r - 1;
                            if (anchor >= trim_left && anchor < trim_right - 1) {
                                remaining_bases += op.len;
                            }
                            break;
                        }
                        case 'D': case 'N':
                            r += op.len;
                            break;
                        default:
                            break;
                    }
                }
            }

            if (remaining_bases < min_trimmed_u || remaining_bases == 0) {
                ++seg.dropped_short_reads;
                continue;
            }

            ++seg.trimmed_reads;

            // Optional soft-clipped SAM output
            if (do_sam_out) {
                if (!write_trimmed_sam_record(
                        writer, line, pos_field_start, rnext_field_start, mapq_sv,
                        cigar_ops, ref_start, ref_end, trim_left, trim_right,
                        mid_ops, io_errno)) {
                    ok = false;
                    err_msg = "Failed writing SAM record to sam_out_fd";
                    break;
                }
            }

            // Flat-array pileup accumulation (ZERO BAQ, O(1) per base)
            const bool has_qual = (qual_sv.size() == seq_sv.size() &&
                                   !(qual_sv.size() == 1 && qual_sv[0] == '*'));
            const int64_t eff_left = std::max<int64_t>(0, trim_left);
            const int64_t eff_right = std::min<int64_t>(seg.ref_length, trim_right);
            if (eff_left >= eff_right) continue;

            const char* const seq_data = seq_sv.data();
            const char* const qual_data = qual_sv.data();
            const size_t seq_len = seq_sv.size();
            PileupPos* const pileup = seg.pileup.data();

            int64_t r = ref_start;
            size_t qpos = 0;
            int64_t last_anchor_pos = -1;
            bool last_anchor_ok = false;

            for (const auto& op : cigar_ops) {
                const uint32_t olen = op.len;
                switch (op.op) {
                    case 'M':
                    case '=':
                    case 'X': {
                        const int64_t r_end = r + olen;
                        if (r_end > eff_left && r < eff_right) {
                            const int64_t start_k = (r < eff_left) ? (eff_left - r) : 0;
                            const int64_t end_k = std::min<int64_t>(olen, eff_right - r);
                            if (has_qual) {
                                for (int64_t k = start_k; k < end_k; ++k) {
                                    const uint32_t rp = static_cast<uint32_t>(r + k);
                                    PileupPos& cell = pileup[rp];
                                    if (cell.raw_depth < depth_cap) {
                                        ++cell.raw_depth;
                                        last_anchor_pos = rp;
                                        last_anchor_ok = true;
                                        const int q = static_cast<int>(
                                            static_cast<unsigned char>(qual_data[qpos + static_cast<size_t>(k)])) - 33;
                                        if (q >= min_qual) {
                                            const int8_t b = BASE_TO_IDX[
                                                static_cast<unsigned char>(seq_data[qpos + static_cast<size_t>(k)])];
                                            if (b >= 0) ++cell.cnt[b];
                                        }
                                    } else {
                                        last_anchor_pos = rp;
                                        last_anchor_ok = false;
                                    }
                                }
                            } else {
                                const bool pass_q = (30 >= min_qual);
                                for (int64_t k = start_k; k < end_k; ++k) {
                                    const uint32_t rp = static_cast<uint32_t>(r + k);
                                    PileupPos& cell = pileup[rp];
                                    if (cell.raw_depth < depth_cap) {
                                        ++cell.raw_depth;
                                        last_anchor_pos = rp;
                                        last_anchor_ok = true;
                                        if (pass_q) {
                                            const int8_t b = BASE_TO_IDX[
                                                static_cast<unsigned char>(seq_data[qpos + static_cast<size_t>(k)])];
                                            if (b >= 0) ++cell.cnt[b];
                                        }
                                    } else {
                                        last_anchor_pos = rp;
                                        last_anchor_ok = false;
                                    }
                                }
                            }
                        }
                        r = r_end;
                        qpos += olen;
                        break;
                    }
                    case 'D': {
                        const int64_t r_end = r + olen;
                        if (r_end > eff_left && r < eff_right) {
                            int anchor_q = 30;
                            if (has_qual) {
                                if (qpos > 0) {
                                    anchor_q = static_cast<int>(
                                        static_cast<unsigned char>(qual_data[qpos - 1])) - 33;
                                } else if (qpos < seq_len) {
                                    anchor_q = static_cast<int>(
                                        static_cast<unsigned char>(qual_data[qpos])) - 33;
                                }
                            }
                            const bool pass_q = (anchor_q >= min_qual);
                            const int64_t start_k = (r < eff_left) ? (eff_left - r) : 0;
                            const int64_t end_k = std::min<int64_t>(olen, eff_right - r);
                            for (int64_t k = start_k; k < end_k; ++k) {
                                const uint32_t rp = static_cast<uint32_t>(r + k);
                                PileupPos& cell = pileup[rp];
                                if (cell.raw_depth < depth_cap) {
                                    ++cell.raw_depth;
                                    if (pass_q) ++cell.cnt[4];
                                }
                            }
                        }
                        r = r_end;
                        break;
                    }
                    case 'I': {
                        const int64_t anchor = r - 1;
                        if (olen > 0 && olen <= 512 &&
                            anchor >= trim_left && anchor < trim_right - 1 &&
                            anchor >= 0 && anchor < static_cast<int64_t>(seg.ref_length)) {
                            const bool anchor_ok = (anchor == last_anchor_pos)
                                ? last_anchor_ok
                                : (pileup[anchor].raw_depth < depth_cap);
                            if (anchor_ok) {
                                bool pass_q = true;
                                if (has_qual) {
                                    int64_t sum_q = 0;
                                    for (uint32_t j = 0; j < olen; ++j) {
                                        sum_q += static_cast<int>(
                                            static_cast<unsigned char>(qual_data[qpos + j])) - 33;
                                    }
                                    pass_q = (sum_q >= static_cast<int64_t>(min_qual) * static_cast<int64_t>(olen));
                                } else {
                                    pass_q = (30 >= min_qual);
                                }
                                if (pass_q) {
                                    char ins_buf[512];
                                    bool all_acgt = true;
                                    for (uint32_t j = 0; j < olen; ++j) {
                                        char u = BASE_TO_UPPER[
                                            static_cast<unsigned char>(seq_data[qpos + j])];
                                        if (u == 0) {
                                            all_acgt = false;
                                            break;
                                        }
                                        ins_buf[j] = u;
                                    }
                                    if (all_acgt) {
                                        add_insertion(seg, static_cast<uint32_t>(anchor), ins_buf, olen);
                                    }
                                }
                            }
                        }
                        qpos += olen;
                        break;
                    }
                    case 'N':
                        r += olen;
                        break;
                    case 'S':
                        qpos += olen;
                        break;
                    case 'H':
                    case 'P':
                        break;
                    default:
                        break;
                }
            }
        }

        if (ok && io_errno != 0) {
            ok = false;
            err_msg = "Failed reading SAM stream from sam_fd";
        }
        if (ok && do_sam_out && !writer.flush(io_errno)) {
            ok = false;
            err_msg = "Failed flushing SAM output to sam_out_fd";
        }

        // Consensus calling & FASTA writing for every segment
        if (ok) {
            std::string consensus;
            for (auto& seg : segments) {
                const uint32_t L = seg.ref_length;
                consensus.clear();
                consensus.reserve(L + 64);

                uint64_t depth_sum = 0;
                uint64_t covered_1x = 0;
                uint64_t covered_min = 0;
                const uint32_t breadth_thresh = (min_depth_u > 0) ? min_depth_u : 1u;

                for (uint32_t r = 0; r < L; ++r) {
                    const PileupPos& cell = seg.pileup[r];
                    depth_sum += cell.raw_depth;
                    if (cell.raw_depth >= 1) ++covered_1x;

                    const uint32_t cA = cell.cnt[0];
                    const uint32_t cC = cell.cnt[1];
                    const uint32_t cG = cell.cnt[2];
                    const uint32_t cT = cell.cnt[3];
                    const uint32_t cDel = cell.cnt[4];
                    const uint32_t qual_depth = cA + cC + cG + cT + cDel;

                    if (qual_depth >= breadth_thresh) ++covered_min;

                    if (qual_depth == 0 || qual_depth < min_depth_u) {
                        consensus.push_back('N');
                        continue;
                    }

                    const double qd = static_cast<double>(qual_depth);
                    const uint32_t max_nt = std::max(std::max(cA, cC), std::max(cG, cT));
                    const bool del_called =
                        (cDel > max_nt) && (static_cast<double>(cDel) / qd >= min_indel_freq);

                    if (!del_called) {
                        const uint32_t nt_total = cA + cC + cG + cT;
                        if (nt_total == 0) {
                            consensus.push_back('N');
                        } else {
                            // Sort 4 (count, idx) pairs descending using tiny sorting network
                            struct BaseCount { uint32_t cnt; uint8_t idx; };
                            BaseCount arr[4] = {{cA, 0}, {cC, 1}, {cG, 2}, {cT, 3}};
                            auto cmp_swap = [](BaseCount& a, BaseCount& b) {
                                if (b.cnt > a.cnt || (b.cnt == a.cnt && b.idx < a.idx)) {
                                    std::swap(a, b);
                                }
                            };
                            cmp_swap(arr[0], arr[1]);
                            cmp_swap(arr[2], arr[3]);
                            cmp_swap(arr[0], arr[2]);
                            cmp_swap(arr[1], arr[3]);
                            cmp_swap(arr[1], arr[2]);

                            uint32_t cum = 0;
                            uint8_t mask = 0;
                            for (int i = 0; i < 4; ++i) {
                                if (arr[i].cnt == 0) break;
                                cum += arr[i].cnt;
                                mask |= static_cast<uint8_t>(1u << arr[i].idx);
                                if (i + 1 < 4 && arr[i + 1].cnt == arr[i].cnt) continue;
                                if (static_cast<double>(cum) / qd >= min_freq) break;
                            }
                            if (static_cast<double>(cum) / qd < min_freq) {
                                consensus.push_back('N');
                            } else {
                                consensus.push_back(IUPAC_TABLE[mask]);
                            }
                        }
                    }

                    // Insertion check after position r
                    const int32_t slot = seg.ins_slot[r];
                    if (slot >= 0) {
                        const auto& bucket = seg.ins_buckets[static_cast<size_t>(slot)];
                        const std::string* best_ins = nullptr;
                        uint32_t best_cnt = 0;
                        for (const auto& kv : bucket) {
                            if (kv.second > best_cnt ||
                                (kv.second == best_cnt && best_ins != nullptr && kv.first < *best_ins)) {
                                best_cnt = kv.second;
                                best_ins = &kv.first;
                            }
                        }
                        if (best_ins != nullptr &&
                            best_cnt >= min_depth_u &&
                            static_cast<double>(best_cnt) / qd >= min_indel_freq) {
                            consensus.append(*best_ins);
                        }
                    }
                }

                // Compute summary metrics
                uint64_t non_n = 0;
                for (char c : consensus) {
                    if (c != 'N') ++non_n;
                }
                seg.consensus_length = consensus.size();
                seg.non_n_bases = non_n;
                seg.percent_non_n = (seg.consensus_length > 0)
                    ? (100.0 * static_cast<double>(non_n) / static_cast<double>(seg.consensus_length))
                    : 0.0;
                seg.mean_depth = (L > 0)
                    ? (static_cast<double>(depth_sum) / static_cast<double>(L))
                    : 0.0;
                seg.breadth_1x = (L > 0)
                    ? (100.0 * static_cast<double>(covered_1x) / static_cast<double>(L))
                    : 0.0;
                seg.breadth_min_depth = (L > 0)
                    ? (100.0 * static_cast<double>(covered_min) / static_cast<double>(L))
                    : 0.0;
                seg.percentage_mapped = (total_primary_reads > 0)
                    ? (100.0 * static_cast<double>(seg.mapped_reads) / static_cast<double>(total_primary_reads))
                    : 0.0;

                // Write consensus FASTA
                if (!seg.consensus_path.empty()) {
                    std::filesystem::path out_p(seg.consensus_path);
                    if (out_p.has_parent_path()) {
                        std::error_code ec;
                        std::filesystem::create_directories(out_p.parent_path(), ec);
                    }
                    FILE* fp = std::fopen(seg.consensus_path.c_str(), "wb");
                    if (!fp) {
                        ok = false;
                        io_errno = errno;
                        err_msg = "Failed to open consensus path: " + seg.consensus_path;
                        break;
                    }
                    std::string header;
                    header.reserve(sample_name.size() + 2);
                    header.push_back('>');
                    header.append(sample_name);
                    header.push_back('\n');
                    bool w_ok = (std::fwrite(header.data(), 1, header.size(), fp) == header.size()) &&
                                (consensus.empty() || std::fwrite(consensus.data(), 1, consensus.size(), fp) == consensus.size()) &&
                                (std::fputc('\n', fp) != EOF);
                    int close_rc = std::fclose(fp);
                    if (!w_ok || close_rc != 0) {
                        ok = false;
                        io_errno = (errno != 0) ? errno : EIO;
                        err_msg = "Failed to write consensus FASTA: " + seg.consensus_path;
                        break;
                    }
                }
            }
        }
    } catch (const std::exception& ex) {
        ok = false;
        err_msg = ex.what();
    }
    Py_END_ALLOW_THREADS

    if (!ok) {
        if (io_errno != 0) {
            errno = io_errno;
            PyErr_SetFromErrno(PyExc_OSError);
        } else {
            PyErr_SetString(PyExc_RuntimeError, err_msg.empty() ? "stream_assemble failed" : err_msg.c_str());
        }
        return nullptr;
    }

    // Build return dict (GIL held)
    PyRef result(PyDict_New());
    if (!result) return nullptr;

    if (!dict_set_steal(result.get(), "total_primary_reads", PyLong_FromUnsignedLongLong(total_primary_reads)))
        return nullptr;
    if (!dict_set_steal(result.get(), "unmapped_reads", PyLong_FromUnsignedLongLong(unmapped_reads)))
        return nullptr;

    PyRef segs_dict(PyDict_New());
    if (!segs_dict) return nullptr;
    for (const auto& seg : segments) {
        PyRef sdict(PyDict_New());
        if (!sdict) return nullptr;
        if (!dict_set_steal(sdict.get(), "contig", PyUnicode_FromStringAndSize(seg.contig.data(), static_cast<Py_ssize_t>(seg.contig.size())))) return nullptr;
        if (!dict_set_steal(sdict.get(), "ref_length", PyLong_FromUnsignedLong(seg.ref_length))) return nullptr;
        if (!dict_set_steal(sdict.get(), "mapped_reads", PyLong_FromUnsignedLongLong(seg.mapped_reads))) return nullptr;
        if (!dict_set_steal(sdict.get(), "trimmed_reads", PyLong_FromUnsignedLongLong(seg.trimmed_reads))) return nullptr;
        if (!dict_set_steal(sdict.get(), "reads_with_primers", PyLong_FromUnsignedLongLong(seg.reads_with_primers))) return nullptr;
        if (!dict_set_steal(sdict.get(), "reads_without_primers", PyLong_FromUnsignedLongLong(seg.reads_without_primers))) return nullptr;
        if (!dict_set_steal(sdict.get(), "dropped_short_reads", PyLong_FromUnsignedLongLong(seg.dropped_short_reads))) return nullptr;
        if (!dict_set_steal(sdict.get(), "mean_depth", PyFloat_FromDouble(seg.mean_depth))) return nullptr;
        if (!dict_set_steal(sdict.get(), "breadth_1x", PyFloat_FromDouble(seg.breadth_1x))) return nullptr;
        if (!dict_set_steal(sdict.get(), "breadth_min_depth", PyFloat_FromDouble(seg.breadth_min_depth))) return nullptr;
        if (!dict_set_steal(sdict.get(), "consensus_length", PyLong_FromUnsignedLongLong(seg.consensus_length))) return nullptr;
        if (!dict_set_steal(sdict.get(), "non_n_bases", PyLong_FromUnsignedLongLong(seg.non_n_bases))) return nullptr;
        if (!dict_set_steal(sdict.get(), "percent_non_n", PyFloat_FromDouble(seg.percent_non_n))) return nullptr;
        if (!dict_set_steal(sdict.get(), "percentage_mapped", PyFloat_FromDouble(seg.percentage_mapped))) return nullptr;

        PyRef seg_key(PyUnicode_FromStringAndSize(seg.name.data(), static_cast<Py_ssize_t>(seg.name.size())));
        if (!seg_key) return nullptr;
        if (PyDict_SetItem(segs_dict.get(), seg_key.get(), sdict.get()) < 0) return nullptr;
    }
    if (PyDict_SetItemString(result.get(), "segments", segs_dict.get()) < 0) return nullptr;

    // Return primer counts in exact input primer order (preserves per-segment counts even if names repeat)
    PyRef pcounts_list(PyList_New(static_cast<Py_ssize_t>(primer_counts.size())));
    if (!pcounts_list) return nullptr;
    for (size_t i = 0; i < primer_counts.size(); ++i) {
        PyObject* pval = PyLong_FromUnsignedLongLong(primer_counts[i]);
        if (!pval) return nullptr;
        PyList_SET_ITEM(pcounts_list.get(), static_cast<Py_ssize_t>(i), pval);
    }
    if (PyDict_SetItemString(result.get(), "primer_counts", pcounts_list.get()) < 0) return nullptr;

    return result.release();
}

// ---------------------------------------------------------------------------
// 2. fastq_qc_and_trim(...)
// ---------------------------------------------------------------------------
PyObject* py_fastq_qc_and_trim(PyObject* /*self*/, PyObject* args, PyObject* kwargs) {
    static const char* kwlist[] = {
        "input_path",
        "output_path",
        "min_qual",
        "min_length",
        "max_length",
        "headcrop",
        "tailcrop",
        nullptr
    };

    PyObject* py_in = nullptr;
    PyObject* py_out = Py_None;
    double min_qual = 7.0;
    int min_length = 50;
    int max_length = 0;
    int headcrop = 0;
    int tailcrop = 0;

    if (!PyArg_ParseTupleAndKeywords(
            args, kwargs, "O|Odiiii",
            const_cast<char**>(kwlist),
            &py_in, &py_out,
            &min_qual, &min_length, &max_length, &headcrop, &tailcrop)) {
        return nullptr;
    }

    if (min_length < 0 || max_length < 0 || headcrop < 0 || tailcrop < 0) {
        PyErr_SetString(PyExc_ValueError, "min_length, max_length, headcrop, and tailcrop must be non-negative");
        return nullptr;
    }

    std::string input_path;
    if (!extract_fspath(py_in, input_path)) return nullptr;

    std::string output_path;
    const bool has_output = (py_out != nullptr && py_out != Py_None);
    if (has_output) {
        if (!extract_fspath(py_out, output_path)) return nullptr;
    }

    // Ensure Phred lookup table is initialized before releasing GIL
    const auto& err_tbl = phred_err_table();

    uint64_t input_reads = 0;
    uint64_t input_bases = 0;
    uint64_t output_reads = 0;
    uint64_t output_bases = 0;
    double mean_length = 0.0;
    double median_length = 0.0;
    uint64_t n50 = 0;
    double mean_quality = 0.0;
    double q10_pct = 0.0;
    double q20_pct = 0.0;
    double q30_pct = 0.0;
    double gc_pct = 0.0;

    int io_errno = 0;
    std::string err_msg;
    std::string err_filename;
    bool ok = true;

    Py_BEGIN_ALLOW_THREADS
    try {
        gzFile in_gz = gzopen(input_path.c_str(), "rb");
        if (!in_gz) {
            ok = false;
            io_errno = (errno != 0) ? errno : ENOENT;
            err_filename = input_path;
        } else {
            gzbuffer(in_gz, 131072);

            gzFile out_gz = nullptr;
            FILE* out_fp = nullptr;
            std::vector<char> out_buf;
            size_t out_buf_used = 0;
            constexpr size_t OUT_BUF_CAP = 262144;
            const bool out_is_gz = has_output && ends_with_gz(output_path);

            auto flush_out = [&]() -> bool {
                if (out_buf_used == 0) return true;
                if (out_is_gz) {
                    size_t off = 0;
                    while (off < out_buf_used) {
                        unsigned int chunk = static_cast<unsigned int>(
                            std::min<size_t>(out_buf_used - off, 1u << 20));
                        int w = gzwrite(out_gz, out_buf.data() + off, chunk);
                        if (w <= 0) {
                            io_errno = (errno != 0) ? errno : EIO;
                            err_filename = output_path;
                            return false;
                        }
                        off += static_cast<size_t>(w);
                    }
                } else {
                    if (std::fwrite(out_buf.data(), 1, out_buf_used, out_fp) != out_buf_used) {
                        io_errno = (errno != 0) ? errno : EIO;
                        err_filename = output_path;
                        return false;
                    }
                }
                out_buf_used = 0;
                return true;
            };

            auto append_out = [&](const char* data, size_t len) -> bool {
                if (len == 0) return true;
                if (len <= OUT_BUF_CAP - out_buf_used) {
                    std::memcpy(out_buf.data() + out_buf_used, data, len);
                    out_buf_used += len;
                    return true;
                }
                if (!flush_out()) return false;
                if (len >= OUT_BUF_CAP) {
                    if (out_is_gz) {
                        size_t off = 0;
                        while (off < len) {
                            unsigned int chunk = static_cast<unsigned int>(
                                std::min<size_t>(len - off, 1u << 20));
                            int w = gzwrite(out_gz, data + off, chunk);
                            if (w <= 0) {
                                io_errno = (errno != 0) ? errno : EIO;
                                err_filename = output_path;
                                return false;
                            }
                            off += static_cast<size_t>(w);
                        }
                    } else {
                        if (std::fwrite(data, 1, len, out_fp) != len) {
                            io_errno = (errno != 0) ? errno : EIO;
                            err_filename = output_path;
                            return false;
                        }
                    }
                    return true;
                }
                std::memcpy(out_buf.data(), data, len);
                out_buf_used = len;
                return true;
            };

            if (has_output) {
                std::filesystem::path out_p(output_path);
                if (out_p.has_parent_path()) {
                    std::error_code ec;
                    std::filesystem::create_directories(out_p.parent_path(), ec);
                }
                out_buf.resize(OUT_BUF_CAP);
                if (out_is_gz) {
                    out_gz = gzopen(output_path.c_str(), "wb1");
                    if (!out_gz) {
                        ok = false;
                        io_errno = (errno != 0) ? errno : EIO;
                        err_filename = output_path;
                    } else {
                        gzbuffer(out_gz, 131072);
                    }
                } else {
                    out_fp = std::fopen(output_path.c_str(), "wb");
                    if (!out_fp) {
                        ok = false;
                        io_errno = (errno != 0) ? errno : EIO;
                        err_filename = output_path;
                    }
                }
            }

            if (ok) {
                GzLineReader reader(in_gz);
                std::vector<uint32_t> read_lengths;
                read_lengths.reserve(16384);

                double sum_read_q = 0.0;
                uint64_t bases_q10 = 0;
                uint64_t bases_q20 = 0;
                uint64_t bases_q30 = 0;
                uint64_t gc_bases = 0;

                std::string header_buf;
                std::string seq_buf;
                std::string_view l1, l2, l3, l4;

                const size_t hcrop = static_cast<size_t>(headcrop);
                const size_t tcrop = static_cast<size_t>(tailcrop);
                const size_t min_len_u = static_cast<size_t>(min_length);
                const size_t max_len_u = static_cast<size_t>(max_length);

                while (reader.next_line(l1, io_errno, err_msg)) {
                    if (l1.empty()) continue;
                    // Copy l1 & l2 into reusable strings before reading subsequent lines
                    // because next_line may refill the buffer and invalidate earlier string_views.
                    if (has_output) {
                        header_buf.assign(l1.data(), l1.size());
                    }
                    if (!reader.next_line(l2, io_errno, err_msg)) break;
                    seq_buf.assign(l2.data(), l2.size());
                    if (!reader.next_line(l3, io_errno, err_msg)) break;
                    if (!reader.next_line(l4, io_errno, err_msg)) break;

                    const size_t L = std::min(seq_buf.size(), l4.size());
                    ++input_reads;
                    input_bases += L;

                    const char* sd = seq_buf.data();
                    const char* qd = l4.data();

                    if (!has_output) {
                        read_lengths.push_back(static_cast<uint32_t>(L));
                        for (size_t i = 0; i < L; ++i) {
                            const unsigned char c = static_cast<unsigned char>(sd[i]);
                            if (c == 'G' || c == 'C' || c == 'g' || c == 'c') ++gc_bases;
                        }
                        double read_err_sum = 0.0;
                        for (size_t i = 0; i < L; ++i) {
                            const unsigned char qc = static_cast<unsigned char>(qd[i]);
                            read_err_sum += err_tbl[qc];
                            if (qc >= 43) {       // Q >= 10 (33 + 10)
                                ++bases_q10;
                                if (qc >= 53) {   // Q >= 20 (33 + 20)
                                    ++bases_q20;
                                    if (qc >= 63) {  // Q >= 30 (33 + 30)
                                        ++bases_q30;
                                    }
                                }
                            }
                        }
                        if (L > 0) {
                            sum_read_q += -10.0 * std::log10(read_err_sum / static_cast<double>(L));
                        }
                    } else if (L > hcrop + tcrop) {
                        const size_t crop_end = L - tcrop;
                        const size_t trimmed_len = crop_end - hcrop;
                        if (trimmed_len >= min_len_u && (max_len_u == 0 || trimmed_len <= max_len_u)) {
                            double crop_err_sum = 0.0;
                            for (size_t i = hcrop; i < crop_end; ++i) {
                                crop_err_sum += err_tbl[static_cast<unsigned char>(qd[i])];
                            }
                            const double trimmed_q = -10.0 * std::log10(
                                crop_err_sum / static_cast<double>(trimmed_len));
                            if (trimmed_q >= min_qual) {
                                ++output_reads;
                                output_bases += trimmed_len;
                                read_lengths.push_back(static_cast<uint32_t>(trimmed_len));
                                sum_read_q += trimmed_q;
                                for (size_t i = hcrop; i < crop_end; ++i) {
                                    const unsigned char c = static_cast<unsigned char>(sd[i]);
                                    if (c == 'G' || c == 'C' || c == 'g' || c == 'c') ++gc_bases;
                                    const unsigned char qc = static_cast<unsigned char>(qd[i]);
                                    if (qc >= 43) {
                                        ++bases_q10;
                                        if (qc >= 53) {
                                            ++bases_q20;
                                            if (qc >= 63) {
                                                ++bases_q30;
                                            }
                                        }
                                    }
                                }
                                static const char plus_nl[3] = {'\n', '+', '\n'};
                                static const char nl = '\n';
                                if (!append_out(header_buf.data(), header_buf.size()) ||
                                    !append_out(&nl, 1) ||
                                    !append_out(sd + hcrop, trimmed_len) ||
                                    !append_out(plus_nl, 3) ||
                                    !append_out(qd + hcrop, trimmed_len) ||
                                    !append_out(&nl, 1)) {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                    }
                }

                if (ok && io_errno != 0) {
                    ok = false;
                    err_filename = input_path;
                }

                if (ok && has_output) {
                    if (!flush_out()) {
                        ok = false;
                    }
                }

                if (ok) {
                    if (!has_output) {
                        output_reads = input_reads;
                        output_bases = input_bases;
                    }
                    const uint64_t stat_reads = has_output ? output_reads : input_reads;
                    const uint64_t stat_bases = has_output ? output_bases : input_bases;
                    if (stat_reads > 0) {
                        mean_length = static_cast<double>(stat_bases) / static_cast<double>(stat_reads);
                        mean_quality = sum_read_q / static_cast<double>(stat_reads);

                        std::sort(read_lengths.begin(), read_lengths.end());
                        const size_t N = read_lengths.size();
                        if (N % 2 == 1) {
                            median_length = static_cast<double>(read_lengths[N / 2]);
                        } else {
                            median_length = 0.5 * (static_cast<double>(read_lengths[N / 2 - 1]) +
                                                   static_cast<double>(read_lengths[N / 2]));
                        }

                        uint64_t cum = 0;
                        for (size_t i = N; i > 0; --i) {
                            cum += read_lengths[i - 1];
                            if (cum * 2 >= stat_bases) {
                                n50 = read_lengths[i - 1];
                                break;
                            }
                        }
                    }
                    if (stat_bases > 0) {
                        const double inv_bases = 100.0 / static_cast<double>(stat_bases);
                        q10_pct = static_cast<double>(bases_q10) * inv_bases;
                        q20_pct = static_cast<double>(bases_q20) * inv_bases;
                        q30_pct = static_cast<double>(bases_q30) * inv_bases;
                        gc_pct = static_cast<double>(gc_bases) * inv_bases;
                    }
                }
            }

            if (out_gz) {
                int rc = gzclose(out_gz);
                if (ok && rc != Z_OK) {
                    ok = false;
                    io_errno = (rc == Z_ERRNO && errno != 0) ? errno : EIO;
                    err_filename = output_path;
                }
            }
            if (out_fp) {
                int rc = std::fclose(out_fp);
                if (ok && rc != 0) {
                    ok = false;
                    io_errno = (errno != 0) ? errno : EIO;
                    err_filename = output_path;
                }
            }
            int in_rc = gzclose(in_gz);
            if (ok && in_rc != Z_OK) {
                ok = false;
                io_errno = (in_rc == Z_ERRNO && errno != 0) ? errno : EIO;
                err_filename = input_path;
            }
        }
    } catch (const std::exception& ex) {
        ok = false;
        err_msg = ex.what();
    }
    Py_END_ALLOW_THREADS

    if (!ok) {
        if (io_errno != 0) {
            errno = io_errno;
            if (!err_filename.empty()) {
                PyErr_SetFromErrnoWithFilename(PyExc_OSError, err_filename.c_str());
            } else {
                PyErr_SetFromErrno(PyExc_OSError);
            }
        } else {
            PyErr_SetString(PyExc_RuntimeError, err_msg.empty() ? "fastq_qc_and_trim failed" : err_msg.c_str());
        }
        return nullptr;
    }

    PyRef result(PyDict_New());
    if (!result) return nullptr;
    if (!dict_set_steal(result.get(), "input_reads", PyLong_FromUnsignedLongLong(input_reads))) return nullptr;
    if (!dict_set_steal(result.get(), "input_bases", PyLong_FromUnsignedLongLong(input_bases))) return nullptr;
    if (!dict_set_steal(result.get(), "output_reads", PyLong_FromUnsignedLongLong(output_reads))) return nullptr;
    if (!dict_set_steal(result.get(), "output_bases", PyLong_FromUnsignedLongLong(output_bases))) return nullptr;
    if (!dict_set_steal(result.get(), "mean_length", PyFloat_FromDouble(mean_length))) return nullptr;
    if (!dict_set_steal(result.get(), "median_length", PyFloat_FromDouble(median_length))) return nullptr;
    if (!dict_set_steal(result.get(), "n50", PyLong_FromUnsignedLongLong(n50))) return nullptr;
    if (!dict_set_steal(result.get(), "mean_quality", PyFloat_FromDouble(mean_quality))) return nullptr;
    if (!dict_set_steal(result.get(), "q10_pct", PyFloat_FromDouble(q10_pct))) return nullptr;
    if (!dict_set_steal(result.get(), "q20_pct", PyFloat_FromDouble(q20_pct))) return nullptr;
    if (!dict_set_steal(result.get(), "q30_pct", PyFloat_FromDouble(q30_pct))) return nullptr;
    if (!dict_set_steal(result.get(), "gc_pct", PyFloat_FromDouble(gc_pct))) return nullptr;

    return result.release();
}

// ---------------------------------------------------------------------------
// 3. count_fastq_fast(path: str) -> int
// ---------------------------------------------------------------------------
PyObject* py_count_fastq_fast(PyObject* /*self*/, PyObject* args) {
    PyObject* py_path = nullptr;
    if (!PyArg_ParseTuple(args, "O", &py_path)) {
        return nullptr;
    }

    std::string path;
    if (!extract_fspath(py_path, path)) return nullptr;

    uint64_t lines = 0;
    int io_errno = 0;
    std::string err_msg;
    bool ok = true;

    Py_BEGIN_ALLOW_THREADS
    try {
        gzFile gz = gzopen(path.c_str(), "rb");
        if (!gz) {
            ok = false;
            io_errno = (errno != 0) ? errno : ENOENT;
        } else {
            gzbuffer(gz, 65536);
            std::vector<char> buf(65536);
            uint64_t total_bytes = 0;
            char last_byte = '\n';

            while (true) {
                int n = gzread(gz, buf.data(), static_cast<unsigned int>(buf.size()));
                if (n < 0) {
                    int zerr = 0;
                    const char* zmsg = gzerror(gz, &zerr);
                    io_errno = (zerr == Z_ERRNO && errno != 0) ? errno : EIO;
                    err_msg = zmsg ? zmsg : "zlib read error";
                    ok = false;
                    break;
                }
                if (n == 0) break;

                const char* data = buf.data();
                uint64_t chunk_nl = 0;
                for (int i = 0; i < n; ++i) {
                    chunk_nl += (data[i] == '\n');
                }
                lines += chunk_nl;
                total_bytes += static_cast<uint64_t>(n);
                last_byte = data[n - 1];
            }

            if (ok && total_bytes > 0 && last_byte != '\n') {
                ++lines;
            }

            int rc = gzclose(gz);
            if (ok && rc != Z_OK) {
                ok = false;
                io_errno = (rc == Z_ERRNO && errno != 0) ? errno : EIO;
            }
        }
    } catch (const std::exception& ex) {
        ok = false;
        err_msg = ex.what();
    }
    Py_END_ALLOW_THREADS

    if (!ok) {
        if (io_errno != 0) {
            errno = io_errno;
            PyErr_SetFromErrnoWithFilename(PyExc_OSError, path.c_str());
        } else {
            PyErr_SetString(PyExc_RuntimeError, err_msg.empty() ? "count_fastq_fast failed" : err_msg.c_str());
        }
        return nullptr;
    }

    return PyLong_FromUnsignedLongLong(lines / 4);
}

// ---------------------------------------------------------------------------
// Module definition
// ---------------------------------------------------------------------------
PyMethodDef NativeMethods[] = {
    {
        "stream_assemble",
        reinterpret_cast<PyCFunction>(py_stream_assemble),
        METH_VARARGS | METH_KEYWORDS,
        "Stream SAM records from a file descriptor, trim amplicon primers, "
        "accumulate per-contig pileup, call consensus FASTAs, and return metrics."
    },
    {
        "fastq_qc_and_trim",
        reinterpret_cast<PyCFunction>(py_fastq_qc_and_trim),
        METH_VARARGS | METH_KEYWORDS,
        "Compute FASTQ QC metrics and optionally crop/quality-filter reads to plain or gzipped FASTQ."
    },
    {
        "count_fastq_fast",
        py_count_fastq_fast,
        METH_VARARGS,
        "Count FASTQ reads in a plain or gzipped FASTQ file using zlib buffered reads."
    },
    {nullptr, nullptr, 0, nullptr}
};

PyModuleDef NativeModule = {
    PyModuleDef_HEAD_INIT,
    "_core",
    "Compiled C++17 native accelerator for SNVler.",
    -1,
    NativeMethods,
    nullptr,
    nullptr,
    nullptr,
    nullptr
};

}  // namespace

PyMODINIT_FUNC PyInit__core(void) {
    return PyModule_Create(&NativeModule);
}
