#!/usr/bin/env python3
"""Download BAliBASE 3.0 into benchmark/work/balibase/ (gitignored; nothing is committed).

Source: BAliBASE 3.0 reference sets 1 to 5 (Thompson, Koehl, Ripp & Poch, 2005,
https://doi.org/10.1002/prot.20527), from https://bigest-icube.fr/balibase/BalibaseDownload/.
It unpacks to bb3_release/RV11 ... RV50: per test an unaligned .tfa file and a curated reference
alignment in .msf (and .xml) format. Skips the download when the folder is already there.

Usage: python3 benchmark/fetch_balibase.py
"""
import os
import tarfile
import urllib.request

URL = "https://bigest-icube.fr/balibase/BalibaseDownload/BAliBASE_R1-5.tar.gz"
HERE = os.path.dirname(os.path.abspath(__file__))
TARGET = os.path.join(HERE, "work", "balibase")


def main():
    if os.path.isdir(os.path.join(TARGET, "bb3_release")):
        print("BAliBASE already in " + TARGET)
        return
    os.makedirs(TARGET, exist_ok=True)
    archive = os.path.join(TARGET, "BAliBASE_R1-5.tar.gz")
    urllib.request.urlretrieve(URL, archive)
    with tarfile.open(archive) as tar:
        tar.extractall(TARGET, filter="data")  # "data" refuses absolute paths and links out of TARGET
    os.remove(archive)
    print("BAliBASE unpacked in " + TARGET)


if __name__ == "__main__":
    main()
