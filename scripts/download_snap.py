"""Download the two SNAP networks into data/raw/ (each is skipped if already there)."""

import urllib.request

from src.networks import LASTFM_FILE, SNAP_FILE

DOWNLOADS = [
    ("https://snap.stanford.edu/data/facebook_combined.txt.gz", SNAP_FILE),
    ("https://snap.stanford.edu/data/lastfm_asia.zip", LASTFM_FILE),
]


def download(url, path):
    if path.exists():
        print(f"already downloaded: {path}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {url}")
    urllib.request.urlretrieve(url, path)
    print(f"saved {path} ({path.stat().st_size} bytes)")


def main():
    for url, path in DOWNLOADS:
        download(url, path)


if __name__ == "__main__":
    main()
