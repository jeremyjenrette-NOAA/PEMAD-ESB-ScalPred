"""Minimal reader for R save() files (XDR, version 2/3) -> dict of objects.
Data frames come back as dict(column -> numpy array / list of str). Enough for allimg_2026.RData."""
import gzip, struct
import numpy as np

NILVALUE, REFSXP, ALTREP = 254, 255, 238
SPECIAL = {253, 252, 251, 250, 242, 241}


class R:
    def __init__(self, buf):
        self.b = memoryview(buf); self.p = 0; self.refs = []

    def i(self):
        v = struct.unpack_from(">i", self.b, self.p)[0]; self.p += 4; return v

    def length(self):
        n = self.i()
        if n == -1:
            hi, lo = self.i(), self.i(); n = (hi << 32) + lo
        return n

    def item(self):
        flags = self.i()
        t = flags & 0xFF
        has_attr, has_tag = flags & (1 << 9), flags & (1 << 10)
        if t == NILVALUE or t in SPECIAL:
            return None
        if t == REFSXP:
            idx = flags >> 8
            if idx == 0:
                idx = self.i()
            return self.refs[idx - 1]
        if t == 1:  # SYMSXP
            s = self.item(); self.refs.append(("sym", s)); return ("sym", s)
        if t in (247, 248, 249):  # PERSIST/PACKAGE/NAMESPACE: string vector follows
            self.i(); n = self.i(); v = [self.item() for _ in range(n)]; self.refs.append(v); return v
        if t == 4:  # ENVSXP
            self.i(); env = {}; self.refs.append(env)
            env["enclos"] = self.item(); env["frame"] = self.item(); env["hashtab"] = self.item(); env["attr"] = self.item()
            return env
        if t == 22:  # EXTPTRSXP (e.g. data.table .internal.selfref)
            obj = {"extptr": True}; self.refs.append(obj); self.item(); self.item()
            if has_attr:
                self.item()
            return obj
        if t == 23:  # WEAKREFSXP
            obj = {"weakref": True}; self.refs.append(obj)
            if has_attr:
                self.item()
            return obj
        if t in (2, 6, 3, 5, 17, 239, 240):  # pairlist-like
            out = []
            while True:
                attr = self.item() if has_attr else None
                tag = self.item() if has_tag else None
                car = self.item()
                out.append((tag[1] if isinstance(tag, tuple) else tag, car))
                nf = self.i(); t2 = nf & 0xFF
                if t2 == NILVALUE:
                    break
                if t2 not in (2, 6, 3, 5, 17, 239, 240):
                    self.p -= 4; out.append((None, self.item())); break
                has_attr, has_tag = nf & (1 << 9), nf & (1 << 10)
            return ("pairlist", out)
        if t == ALTREP:
            info = self.item(); state = self.item(); attr = self.item()
            cls = info[1][0][1][1] if isinstance(info, tuple) else None
            if cls in ("compact_intseq", "compact_realseq"):
                n, start, inc = state
                v = start + inc * np.arange(int(n))
            elif cls and cls.startswith("wrap_"):
                v = state[1][0] if isinstance(state, tuple) else state[0]
            elif cls == "deferred_string":
                v = state[1][0][1] if isinstance(state, tuple) else state
                v = [str(x) for x in v]
            else:
                v = state
            return self._attach(v, attr)
        if t == 9:  # CHARSXP
            n = self.i()
            if n == -1:
                return None
            s = bytes(self.b[self.p:self.p + n]).decode("utf-8", "replace"); self.p += n; return s
        if t in (10, 13):
            n = self.length(); v = np.frombuffer(self.b, ">i4", n, self.p).astype(np.int64); self.p += 4 * n
            v = np.where(v == -2147483648, np.nan, v) if t == 13 and (v == -2147483648).any() else v
        elif t == 14:
            n = self.length(); v = np.frombuffer(self.b, ">f8", n, self.p).astype(np.float64); self.p += 8 * n
        elif t == 15:
            n = self.length(); v = np.frombuffer(self.b, ">f8", 2 * n, self.p); self.p += 16 * n
        elif t == 16:
            n = self.length(); v = [self.item() for _ in range(n)]
        elif t in (19, 20):
            n = self.length(); v = [self.item() for _ in range(n)]
        elif t == 24:
            n = self.length(); v = bytes(self.b[self.p:self.p + n]); self.p += n
        else:
            raise ValueError(f"unsupported SEXP type {t} at {self.p}")
        attr = self.item() if has_attr else None
        return self._attach(v, attr)

    def _attach(self, v, attr):
        if attr and isinstance(attr, tuple) and attr[0] == "pairlist":
            a = dict(attr[1])
            if "names" in a and isinstance(v, list) and len(a["names"]) == len(v):
                return {"__names__": a["names"], "cols": dict(zip(a["names"], v)), "attrs": a}
            if "levels" in a:
                return {"__factor__": True, "codes": v, "levels": a["levels"]}
        return v


def load_rdata(path):
    raw = gzip.open(path, "rb").read()
    assert raw[:5] in (b"RDX2\n", b"RDX3\n"), raw[:5]
    r = R(raw); r.p = 7  # 'RDXn\n' + 'X\n'
    ver = r.i(); r.i(); r.i()
    if ver == 3:
        n = r.i(); r.p += n
    top = r.item()
    return dict(top[1])
