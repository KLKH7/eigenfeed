"""Download the SNAP ego-Facebook edge list into data/raw/ (skipped if already there)."""

import urllib.request

from src.networks import SNAP_FILE

URL = "https://snap.stanford.edu/data/facebook_combined.txt.gz"


def main():
    if SNAP_FILE.exists():
        print(f"already downloaded: {SNAP_FILE}")
        return
    SNAP_FILE.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {URL}")
    urllib.request.urlretrieve(URL, SNAP_FILE)
    print(f"saved {SNAP_FILE} ({SNAP_FILE.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
