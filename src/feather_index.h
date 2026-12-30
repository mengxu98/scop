#pragma once
#include <unordered_map>
#include <string_view>

namespace {
struct IpcMetadata {
    const unsigned char* data;
    size_t size;
    explicit IpcMetadata(const RawVector& buf) : data(buf.begin()), size(buf.size()) {}
    void check(size_t at, size_t bytes) const {
        if (at > size || bytes > size - at) throw std::out_of_range("IPC metadata");
    }
    uint64_t number(size_t at, int bytes = 4) const {
        check(at, bytes);
        uint64_t out = 0;
        for (int k = bytes - 1; k >= 0; --k) out = (out << 8) | data[at + k];
        return out;
    }
    size_t target(size_t at) const {
        const auto offset = number(at);
        check(at, offset);
        return at + offset;
    }
    size_t field(size_t at, int id) const {
        int64_t offset = number(at);
        if (offset >= 2147483648LL) offset -= 4294967296LL;
        int64_t vt = static_cast<int64_t>(at) - offset;
        if (vt < 0 || static_cast<uint64_t>(vt) >= size) throw std::out_of_range("IPC vtable");
        const int slot = 4 + id * 2;
        if (number(vt, 2) < static_cast<unsigned>(slot + 2)) return 0;
        size_t delta = number(vt + slot, 2);
        check(at, delta);
        return delta ? at + delta : 0;
    }
    size_t ref(size_t at, int id) const {
        size_t pos = field(at, id);
        if (!pos) throw std::out_of_range("IPC field");
        return target(pos);
    }
    uint64_t value(size_t at, int id, int bytes) const {
        size_t pos = field(at, id);
        return pos ? number(pos, bytes) : 0;
    }
};

SEXP feather_index(RawVector footer, RawVector message, CharacterVector requested) {
    try {
        IpcMetadata f(footer), m(message);
        size_t schema = f.ref(f.target(0), 1), fields = f.ref(schema, 1);
        size_t n = f.number(fields);
        if (n < 2 || n > 4000000 || f.value(schema, 0, 2)) return R_NilValue;
        size_t root = m.target(0);
        if (m.value(root, 1, 1) != 3) return R_NilValue;
        size_t batch = m.ref(root, 2), nodes = m.ref(batch, 1), buffers = m.ref(batch, 2);
        if (m.number(nodes) != n || m.number(buffers) != 2*n+1) return R_NilValue;
        auto rows = m.value(batch, 0, 8);
        if (!rows || rows > 1000000) return R_NilValue;
        int codec = -1;
        if (m.field(batch, 3)) {
            size_t comp = m.ref(batch, 3);
            codec = m.value(comp, 0, 1);
            if (codec > 1 || m.value(comp, 1, 1)) return R_NilValue;
        }
        std::unordered_map<std::string_view, int> wanted;
        if (requested.size() >= static_cast<R_xlen_t>(n)) return R_NilValue;
        for (int j = 0; j < requested.size(); ++j) wanted.emplace(CHAR(STRING_ELT(requested,j)), j);
        IntegerVector indices(requested.size(), -1);
        int kind = 0;
        for (size_t j = 0; j < n; ++j) {
            if ((j & 65535) == 0) checkUserInterrupt();
            size_t field = f.target(fields + 4 + j*4);
            if (f.field(field,4) || f.field(field,6)) return R_NilValue;
            int type = f.value(field,2,1);
            size_t name = f.ref(field,0), len = f.number(name);
            f.check(name+4, len);
            std::string_view key(reinterpret_cast<const char*>(f.data + name + 4), len);
            if (j+1 == n) {
                if (key != "motifs" || type != 5) return R_NilValue;
                break;
            }
            if (j == 0) kind = type;
            if (kind != type || (type != 2 && type != 3)) return R_NilValue;
            size_t desc = f.ref(field,3);
            if (type == 2 && (f.value(desc,0,4) != 32 || !f.value(desc,1,1))) return R_NilValue;
            if (type == 3 && f.value(desc,0,2) != 1) return R_NilValue;
            auto hit = wanted.find(key);
            if (hit != wanted.end()) {
                if (indices[hit->second] != -1) return R_NilValue;
                indices[hit->second] = j;
            }
        }
        NumericMatrix spans(indices.size()+2,2);
        for (int k = 0; k < spans.nrow(); ++k) {
            int j = k < indices.size() ? indices[k] : static_cast<int>(n)-1;
            if (j < 0) return R_NilValue;
            size_t node = nodes+4+16*j;
            if (m.number(node,8) != rows || m.number(node+8,8)) return R_NilValue;
            size_t slot = buffers+4+16*(2*j+1+(k == spans.nrow()-1));
            spans(k,0) = m.number(slot,8);
            spans(k,1) = m.number(slot+8,8);
        }
        return List::create(_["total"]=static_cast<int>(n-1), _["rows"]=static_cast<int>(rows),
                            _["integer"]=kind == 2, _["codec"]=codec, _["spans"]=spans);
    } catch (const std::out_of_range&) {
        return R_NilValue;
    }
}
}
