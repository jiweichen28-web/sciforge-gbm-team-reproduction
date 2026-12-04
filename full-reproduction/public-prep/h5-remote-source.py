"""Read a publisher HDF5 by HTTP ranges without reconstructing a prior analysis."""
import hashlib
import io
from pathlib import Path
import subprocess
import tempfile

import h5py


class RangeSource(io.RawIOBase):
    block_size = 2**20

    def __init__(self, url, length, directory):
        super().__init__()
        self.url, self.length, self.position = url, length, 0
        self.directory = directory / hashlib.sha256(url.encode()).hexdigest()[:16]
        self.directory.mkdir(parents=True, exist_ok=True)

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = (0, self.position, self.length)[whence] + offset
        if self.position < 0:
            raise ValueError("Negative file position")
        return self.position

    def readinto(self, buffer):
        output = memoryview(buffer).cast("B")
        count = max(0, min(len(output), self.length - self.position))
        filled = 0
        while filled < count:
            start = (self.position // self.block_size) * self.block_size
            stop = min(start + self.block_size, self.length)
            path = self.directory / f"{start:012d}.bin"
            if not path.is_file() or path.stat().st_size != stop - start:
                with tempfile.TemporaryDirectory(dir=self.directory) as temp:
                    headers = Path(temp) / "headers"
                    partial = Path(temp) / "block"
                    subprocess.run([
                        "curl", "-fSsL", "--retry-all-errors", "--retry", "4", "--max-time", "25",
                        "--range", f"{start}-{stop-1}", "--max-filesize", str(stop-start),
                        "--dump-header", str(headers), "-o", str(partial), self.url,
                    ], check=True)
                    expected = f"content-range: bytes {start}-{stop-1}/{self.length}"
                    if expected not in headers.read_text().lower() or partial.stat().st_size != stop-start:
                        raise IOError(f"Unexpected range header for {start}:{stop}")
                    partial.replace(path)
            step = min(stop-self.position, count-filled)
            with path.open("rb") as stream:
                stream.seek(self.position-start)
                got = stream.readinto(output[filled:filled+step])
            if got != step:
                raise IOError("Short read in cached range")
            self.position += got
            filled += got
        return count

