#pragma once
// Only the read-only whole-file, offset-zero use case in the verifier is supported.
#include <io.h>
#include <fcntl.h>
#include <cstdlib>
#include <cassert>
#define PROT_READ 1
#define MAP_SHARED 1
#define MAP_FAILED ((void*)-1)
static inline void* mmap(void* addr, size_t bytes, int prot, int flags, int fd, long long off) {
    assert(!addr && prot == PROT_READ && flags == MAP_SHARED && off == 0);
    assert(_setmode(fd, _O_BINARY) != -1);
    char *data = static_cast<char*>(std::malloc(bytes));
    assert(data);
    for(size_t i=0; i < bytes;) {
        unsigned take = bytes-i > 1048576 ? 1048576 : unsigned(bytes-i);
        int got = _read(fd, data+i, take);
        assert(got>0 && unsigned(got)<=take);
        i+=got;
    }
    return data;
}
