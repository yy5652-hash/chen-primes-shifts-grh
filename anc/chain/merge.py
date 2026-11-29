"""Join the pieces of the main chain and compress the files. It only copies data; the checkers verify the results."""
import glob
import gzip


def write(path, text):
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=9, mtime=0) as f:
            f.write(text.encode("ascii"))


out = []
for name in sorted(glob.glob("piece_*.txt")):
    for line in open(name):
        v = line.split()
        if ":" not in v[1]:
            v = [v[0], "2:"+v[1], "2:"+v[2]+",3:"+v[3]]
        out.append(" ".join(v))
write("chain.txt.gz", "\n".join(out)+"\n")
print("main chain:", len(out), "entries")
for name in sorted(glob.glob("pairs/g_???.txt")):
    write(name+".gz", open(name).read())
print("pair files:", len(glob.glob("pairs/*.txt.gz")))
