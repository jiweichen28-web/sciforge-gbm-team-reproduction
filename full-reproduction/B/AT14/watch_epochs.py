"""记录正式训练 epoch 文件更新时钟，不接触训练进程。"""
import argparse
from datetime import datetime
from pathlib import Path
import time

parser = argparse.ArgumentParser()
parser.add_argument("epochs", type=Path)
parser.add_argument("out", type=Path)
parser.add_argument("--observations", type=int, default=10)
args = parser.parse_args()
with args.out.open("a", buffering=1) as log:
    if log.tell() == 0:
        log.write("epoch\tepoch_file_mtime\telapsed_since_previous_s\n")
    previous = None
    while args.observations:
        info = args.epochs.stat()
        lines = args.epochs.read_text().splitlines()
        if len(lines) > 1:
            epoch = int(lines[-1].split("\t", 1)[0])
            if previous is None or epoch > previous[0]:
                elapsed = f"{info.st_mtime - previous[1]:.3f}" if previous and epoch == previous[0] + 1 else "NA"
                print(f"{epoch}\t{datetime.fromtimestamp(info.st_mtime).astimezone().isoformat()}\t{elapsed}", file=log)
                previous = (epoch, info.st_mtime)
                args.observations -= 1
        time.sleep(1)
