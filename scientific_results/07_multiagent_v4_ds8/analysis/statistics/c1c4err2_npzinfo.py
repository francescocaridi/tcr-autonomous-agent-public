"""List array names and uncompressed sizes in cached c3r npz files (read-only; no data loaded)."""
import zipfile

for f in ["/workspace/work/statistics/c3r_cache/c3r_fam_full.npz",
          "/workspace/work/statistics/c3r_cache/c3r_screen_final.npz",
          "/workspace/work/statistics/c3r_cache/c3r_rep_full.npz"]:
    z = zipfile.ZipFile(f)
    print(f)
    sel = 0
    for i in z.infolist():
        if i.filename.startswith("sel_"):
            sel += 1
            continue
        print(f"   {i.filename:40s} {i.file_size / 1e6:9.2f} MB")
    print(f"   ({sel} sel_* arrays not listed)")
