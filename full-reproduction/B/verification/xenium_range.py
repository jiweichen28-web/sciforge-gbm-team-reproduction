"""按 BioStudies 文件清单从公开 ZIP 提取细胞表，不下载图像层。"""
import argparse
import io
import json
from pathlib import Path
import subprocess
from urllib.parse import quote
import zipfile

BASE = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/898/S-BIAD2898/Files/"
ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "data/cache/public_sources/xenium_filelist.json"


class RangeFile(io.RawIOBase):
    """限定单次远端读取，支持 ZIP 目录和成员的 seek。"""
    def __init__(self, url, size):
        self.url, self.size = url, size
        self.pos, self.offset, self.block = 0, -1, b""

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, pos, whence=0):
        self.pos = (0, self.pos, self.size)[whence] + pos
        if self.pos < 0:
            raise ValueError("负 ZIP 偏移")
        return self.pos

    def read(self, count=-1):
        remaining = self.size - self.pos
        count = remaining if count < 0 else min(count, remaining)
        if count <= 0:
            return b""
        start = self.pos
        stop = start + count
        if not (self.offset <= start and stop <= self.offset + len(self.block)):
            end = min(self.size, max(stop, start + 2**20))
            expected = end-start
            # 查询参数绑定范围，避免中间缓存跨 Range 重用同一响应。
            url = f"{self.url}?byte_window={start}-{end-1}"
            self.block = subprocess.check_output([
                "curl", "-fsSL", "--max-time", "60", "--max-filesize", str(expected),
                "-r", f"{start}-{end-1}", url])
            if len(self.block) != expected:
                raise OSError("远端字节数与请求范围不符")
            self.offset = start
        self.pos = stop
        return self.block[start-self.offset:stop-self.offset]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--specimen", required=True)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    rows = json.loads(SOURCE.read_text())["items"]
    selected = [r for r in rows if r.get("Specimen") == args.specimen and r.get("file_type") == "spatialdata"]
    if not selected:
        parser.error("BioStudies 清单无该标本")
    for row in selected:
        target = args.out / row["Name"]
        target.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(RangeFile(BASE+quote(row["path"]), row["Size"])) as archive:
            members = [m for m in archive.infolist() if "tables/table/" in m.filename and not m.is_dir()]
            if not members:
                raise ValueError("远端 ZIP 不含清单所指的细胞表")
            print(row["path"], len(members), sum(m.file_size for m in members), flush=True)
            for member in sorted(members, key=lambda m: m.header_offset):
                relative = Path(member.filename.split("tables/table/", 1)[1])
                if relative.is_absolute() or ".." in relative.parts:
                    raise ValueError("不安全的 ZIP 路径")
                dest = target / relative
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(archive.read(member))
        (target / "COMPLETE").write_text(row["path"] + "\n")


if __name__ == "__main__":
    main()
