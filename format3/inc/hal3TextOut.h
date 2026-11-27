/*
 * HAL format 3: text output, plain or BGZF -- gzip members of at most 64 KiB, each with
 * a BC extra field giving its size, as bgzip writes them: readable by gzip, indexable
 * by taffy index and tabix.  A TextOut over its own buffer compresses one piece of the
 * output on its own (a block ends at every 65280 bytes and at finish()), so pieces
 * made on threads and written in order give the same bytes for any number of threads;
 * writeBgzfEof ends the file.
 */
#ifndef _HAL3TEXTOUT_H
#define _HAL3TEXTOUT_H

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <zlib.h>

namespace hal3 {

class ByteSink {
  public:
    virtual ~ByteSink() {}
    virtual void write(const char *p, size_t n) = 0;
};

/* The output: a file, or stdout for the path "stdout". */
class FileSink : public ByteSink {
  public:
    explicit FileSink(const std::string &path) : _own(path != "stdout") {
        _f = _own ? fopen(path.c_str(), "wb") : stdout;
        if (!_f) throw std::runtime_error("cannot write " + path + ": " + strerror(errno));
    }
    ~FileSink() override {
        if (_f && _own) fclose(_f);
    }
    void write(const char *p, size_t n) override {
        if (n && fwrite(p, 1, n, _f) != n) throw std::runtime_error("write failed");
    }
    void close() {
        FILE *f = _f;
        _f = nullptr;
        if (f && (_own ? fclose(f) != 0 : fflush(f) != 0)) throw std::runtime_error("write failed");
    }

  private:
    FILE *_f;
    bool _own;
};

/* Bytes into a string. */
class StringSink : public ByteSink {
  public:
    void write(const char *p, size_t n) override { bytes.append(p, n); }
    std::string bytes;
};

/* Text, written plain or as BGZF: gzip members of at most 64 KiB, each with a BC extra
 * field giving its size, as bgzip writes.  A block is cut every 65280 bytes of text and
 * at finish(), which adds no end-of-file marker (see writeBgzfEof). */
class TextOut {
  public:
    TextOut(ByteSink &out, bool bgzf) : _out(out), _bgzf(bgzf) {}
    ~TextOut() {
        if (_zInit) deflateEnd(&_z);
    }
    TextOut(const TextOut &) = delete;
    TextOut &operator=(const TextOut &) = delete;
    void put(const char *p, size_t n) {
        if (!_bgzf) {
            _out.write(p, n);
            return;
        }
        while (n) {
            size_t k = std::min(n, BLOCK - _buf.size());
            _buf.append(p, k);
            p += k;
            n -= k;
            if (_buf.size() == BLOCK) block();
        }
    }
    void put(const std::string &s) { put(s.data(), s.size()); }
    void finish() {
        if (_bgzf && !_buf.empty()) block();
    }

  private:
    static const size_t BLOCK = 65280;
    ByteSink &_out;
    bool _bgzf;
    std::string _buf;
    z_stream _z;
    bool _zInit = false;
    void block() {
        if (!_zInit) {
            memset(&_z, 0, sizeof _z);
            if (deflateInit2(&_z, Z_DEFAULT_COMPRESSION, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) != Z_OK)
                throw std::runtime_error("deflateInit2 failed");
            _zInit = true;
        } else if (deflateReset(&_z) != Z_OK) {
            throw std::runtime_error("deflateReset failed");
        }
        unsigned char out[65536];
        size_t n = _buf.size();
        _z.next_in = (Bytef *)_buf.data();
        _z.avail_in = (uInt)n;
        _z.next_out = out + 18;
        _z.avail_out = sizeof out - 18 - 8;
        int rc = deflate(&_z, Z_FINISH);
        size_t clen = _z.total_out;
        if (rc != Z_STREAM_END) throw std::runtime_error("BGZF block did not fit");
        size_t total = 18 + clen + 8;
        unsigned char hdr[18] = {0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0,
                                 (unsigned char)((total - 1) & 0xff), (unsigned char)((total - 1) >> 8)};
        memcpy(out, hdr, 18);
        uLong crc = crc32(crc32(0L, Z_NULL, 0), (const Bytef *)_buf.data(), (uInt)n);
        unsigned char *t = out + 18 + clen;
        for (int k = 0; k < 4; k++) t[k] = (unsigned char)(crc >> (8 * k));
        for (int k = 0; k < 4; k++) t[4 + k] = (unsigned char)(n >> (8 * k));
        _out.write((const char *)out, total);
        _buf.clear();
    }
};

inline void writeBgzfEof(ByteSink &out) {
    static const unsigned char eof[28] = {0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43,
                                          2,    0,    0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    out.write((const char *)eof, sizeof eof);
}
}

#endif
