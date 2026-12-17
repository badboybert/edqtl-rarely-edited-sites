# Item 5: repeat/Alu context of the 4 core editing sites (hg38) via UCSC RepeatMasker.
# Supports the inverted-Alu / dsRNA-substrate A-to-I mechanism.
import json, urllib.request, time
sites = {"CELA2B": ("chr1", 15490612), "ALDOA": ("chr16", 30068553),
         "DNASE1": ("chr16", 3678761), "RABGEF1": ("chr7", 66740097)}
def rmsk(chrom, pos, win=300):
    u = (f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;"
         f"chrom={chrom};start={pos-win};end={pos+win}")
    d = json.load(urllib.request.urlopen(u, timeout=45))
    items = d.get("rmsk", [])
    if isinstance(items, dict):
        items = sum(items.values(), [])
    hits = []
    for r in items:
        s, e = int(r["genoStart"]), int(r["genoEnd"])
        cover = "SPANS_SITE" if s <= pos <= e else f"near({min(abs(s-pos),abs(e-pos))}bp)"
        hits.append((r["repName"], r["repClass"], r["repFamily"], r["strand"], cover))
    return hits
out=[]
for g,(c,p) in sites.items():
    try:
        h = rmsk(c,p)
        spans=[x for x in h if x[4]=="SPANS_SITE"]
        near=[x for x in h if x[4]!="SPANS_SITE"]
        line=f"{g:8s} {c}:{p}"
        if spans: line+="  SITE-IN-REPEAT: "+"; ".join(f"{x[0]}({x[1]}/{x[2]},{x[3]})" for x in spans)
        else:     line+="  site not in a repeat"
        if near:  line+="  | nearby: "+", ".join(f"{x[0]}({x[2]},{x[3]},{x[4]})" for x in near[:4])
        print(line); out.append(line)
    except Exception as ex:
        print(f"{g}: ERROR {ex}"); out.append(f"{g}: ERROR {ex}")
    time.sleep(0.5)
open("logs/alu_context.txt","w").write("\n".join(out)+"\n")
