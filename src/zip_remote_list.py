"""List the members of a remote zip using HTTP range requests only (reads the central directory, not the data)."""
import io, sys, urllib.request, zipfile

class RangeFile(io.RawIOBase):
    def __init__(self, url):
        self.url, self.pos, self.bytes_read, self.requests = url, 0, 0, 0
        r = urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60)
        self.size = int(r.headers["Content-Length"])
    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos
    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos
    def read(self, n=-1):
        if n < 0 or self.pos + n > self.size: n = self.size - self.pos
        if n <= 0: return b""
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{self.pos+n-1}"})
        data = urllib.request.urlopen(req, timeout=120).read()
        self.pos += len(data); self.bytes_read += len(data); self.requests += 1
        return data
    def readinto(self, b):
        d = self.read(len(b)); b[:len(d)] = d; return len(d)

def main(names):
    for name in names:
        f = RangeFile(f"https://zenodo.org/records/7992926/files/{name}?download=1")
        infos = zipfile.ZipFile(f).infolist()
        print(f"== {name}: zip size {f.size:,} B | members {len(infos)} | bytes fetched {f.bytes_read:,} in {f.requests} requests")
        for i in sorted(infos, key=lambda i: -i.file_size)[:25]:
            if "__MACOSX" in i.filename or i.filename.endswith("/"): continue
            print(f"   uncompressed {i.file_size:>14,}  compressed {i.compress_size:>14,}  {i.filename}")

if __name__ == "__main__":
    main(sys.argv[1:])
