"""Fetch ONE member of a remote zip by HTTP range request (compressed bytes only), then inflate it locally."""
import sys, struct, zlib, urllib.request, zipfile
sys.path.insert(0, __import__("pathlib").Path(__file__).parent.as_posix())
from zip_remote_list import RangeFile

def fetch_member(zip_name, member, out_path, chunk=8_000_000):
    url = f"https://zenodo.org/records/7992926/files/{zip_name}?download=1"
    f = RangeFile(url); info = zipfile.ZipFile(f).getinfo(member)
    assert info.compress_type in (0, 8), info.compress_type
    hdr = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": f"bytes={info.header_offset}-{info.header_offset+29}"})).read()
    n, m = struct.unpack("<HH", hdr[26:30]); start = info.header_offset + 30 + n + m; end = start + info.compress_size - 1
    d = zlib.decompressobj(-15) if info.compress_type == 8 else None
    got = out = crc = 0
    with open(out_path, "wb") as fh:
        for a in range(start, end + 1, chunk):
            b = min(a + chunk - 1, end)
            data = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}"}), timeout=300).read()
            got += len(data); raw = d.decompress(data) if d else data
            crc = zlib.crc32(raw, crc); out += len(raw); fh.write(raw)
        if d: raw = d.flush(); crc = zlib.crc32(raw, crc); out += len(raw); fh.write(raw)
    assert out == info.file_size and crc == info.CRC, (out, info.file_size, crc, info.CRC)
    print(f"fetched {got:,} B compressed -> {out:,} B, CRC32 OK: {out_path}")

if __name__ == "__main__":
    fetch_member(sys.argv[1], sys.argv[2], sys.argv[3])
