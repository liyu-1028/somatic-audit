// High-speed exact-parity FASTQ probe scanner for src.auditor.probes.
// Implements the exact Pigeonhole 8-mer inverted index + bidirectional competitive
// REF vs ALT flank-mismatch classifier (and optional legacy_cli priority rule).
// Reads TSV probe definitions from argv[1], max_flank_mm from argv[2],
// also_legacy (0/1) from argv[3], and FASTQ records from stdin (plain text, e.g. via gzip -dc).
// Outputs one TSV summary line per probe to stdout.

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

struct Probe {
    std::string eid;
    std::string lf;
    std::string ref_c;
    std::string alt_c;
    std::string rf;
    std::string ref_f;
    std::string ref_r;
    std::string alt_f;
    std::string alt_r;
};

static inline char comp_base(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        case 'a': return 'T';
        case 'c': return 'G';
        case 'g': return 'C';
        case 't': return 'A';
        default:  return 'N';
    }
}

static inline std::string revcomp(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[s.size() - 1 - i] = comp_base(s[i]);
    return r;
}

static inline void upper_inplace(std::string& s) {
    for (char& c : s) {
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
    }
}

static inline uint32_t encode_8mer(const char* p, bool& ok) {
    uint32_t code = 0;
    for (int i = 0; i < 8; ++i) {
        uint32_t v = 0;
        switch (p[i]) {
            case 'A': v = 0; break;
            case 'C': v = 1; break;
            case 'G': v = 2; break;
            case 'T': v = 3; break;
            default: ok = false; return 0;
        }
        code = (code << 2) | v;
    }
    ok = true;
    return code;
}

static inline std::string norm_qname(const std::string& hdr) {
    size_t st = (!hdr.empty() && hdr[0] == '@') ? 1 : 0;
    size_t sp = hdr.find_first_of(" \t\r\n", st);
    std::string tok = (sp == std::string::npos) ? hdr.substr(st) : hdr.substr(st, sp - st);
    if (tok.size() > 2 && tok[tok.size() - 2] == '/' && (tok.back() == '1' || tok.back() == '2')) {
        tok.resize(tok.size() - 2);
    }
    return tok;
}

static inline int best_flank_mm_strand(
    const std::string& seq,
    const std::string& lf,
    const std::string& core,
    const std::string& rf,
    int max_mm
) {
    const size_t clen = core.size();
    const size_t llen = lf.size();
    const size_t rlen = rf.size();
    const size_t slen = seq.size();
    int best = max_mm + 1;
    size_t start = 0;
    while (true) {
        size_t idx = seq.find(core, start);
        if (idx == std::string::npos) break;
        start = idx + 1;
        if (idx < llen || idx + clen + rlen > slen) continue;
        int mm = 0;
        const char* lptr = seq.data() + (idx - llen);
        for (size_t i = 0; i < llen; ++i) {
            if (lptr[i] != lf[i]) {
                if (++mm > max_mm) break;
            }
        }
        if (mm <= max_mm) {
            const char* rptr = seq.data() + (idx + clen);
            for (size_t i = 0; i < rlen; ++i) {
                if (rptr[i] != rf[i]) {
                    if (++mm > max_mm) break;
                }
            }
        }
        if (mm < best) {
            best = mm;
            if (best == 0) return 0;
        }
    }
    return best;
}

static inline int best_flank_mm_bidir(
    const std::string& seq,
    const std::string& seq_rc,
    const std::string& lf,
    const std::string& core,
    const std::string& rf,
    int max_mm
) {
    int m1 = best_flank_mm_strand(seq, lf, core, rf, max_mm);
    if (m1 == 0) return 0;
    int m2 = best_flank_mm_strand(seq_rc, lf, core, rf, max_mm);
    return (m1 < m2) ? m1 : m2;
}

// Returns 0=NO_HIT, 1=ALT, 2=REF, 3=AMBIGUOUS
static inline int classify_comp(
    const std::string& seq,
    const std::string& seq_rc,
    const Probe& pr,
    int max_mm
) {
    int amm = best_flank_mm_bidir(seq, seq_rc, pr.lf, pr.alt_c, pr.rf, max_mm);
    int rmm = best_flank_mm_bidir(seq, seq_rc, pr.lf, pr.ref_c, pr.rf, max_mm);
    bool ah = (amm <= max_mm);
    bool rh = (rmm <= max_mm);
    if (!ah && !rh) return 0;
    if (ah && !rh) return 1;
    if (!ah && rh) return 2;
    if (amm < rmm) return 1;
    if (rmm < amm) return 2;
    return 3;
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    if (argc < 4) {
        std::cerr << "Usage: _fast_probe <probes.tsv> <max_flank_mm> <also_legacy:0|1>\n";
        return 2;
    }
    const std::string probe_path = argv[1];
    const int max_mm = std::stoi(argv[2]);
    const bool also_legacy = (std::stoi(argv[3]) != 0);

    std::vector<Probe> probes;
    std::ifstream pf(probe_path);
    std::string line;
    while (std::getline(pf, line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        Probe p;
        std::getline(ss, p.eid, '\t');
        std::getline(ss, p.lf, '\t');
        std::getline(ss, p.ref_c, '\t');
        std::getline(ss, p.alt_c, '\t');
        std::getline(ss, p.rf, '\t');
        p.ref_f = p.lf + p.ref_c + p.rf;
        p.alt_f = p.lf + p.alt_c + p.rf;
        p.ref_r = revcomp(p.ref_f);
        p.alt_r = revcomp(p.alt_f);
        probes.push_back(std::move(p));
    }

    const size_t n_p = probes.size();
    std::vector<std::vector<uint32_t>> seed_tbl(65536);
    std::vector<uint32_t> fallback_probes;

    auto add_seed_8 = [&](const std::string& s, uint32_t pidx) {
        if (s.size() < 8) return false;
        bool ok1 = false, ok2 = false;
        uint32_t c1 = encode_8mer(s.data(), ok1);
        std::string sr = revcomp(s);
        uint32_t c2 = encode_8mer(sr.data(), ok2);
        if (!ok1 || !ok2) return false;
        auto& v1 = seed_tbl[c1];
        if (std::find(v1.begin(), v1.end(), pidx) == v1.end()) v1.push_back(pidx);
        auto& v2 = seed_tbl[c2];
        if (std::find(v2.begin(), v2.end(), pidx) == v2.end()) v2.push_back(pidx);
        return true;
    };

    for (uint32_t i = 0; i < n_p; ++i) {
        const auto& p = probes[i];
        bool ok = false;
        if (max_mm == 0) {
            ok = add_seed_8(p.alt_f, i) && add_seed_8(p.ref_f, i);
        } else if (max_mm <= 2 && p.lf.size() >= 8 && p.rf.size() >= 8) {
            std::string p1 = p.lf.substr(0, p.lf.size() - 4);
            std::string p3 = p.rf.substr(4);
            std::string p2a = p.lf.substr(p.lf.size() - 4) + p.alt_c + p.rf.substr(0, 4);
            std::string p2r = p.lf.substr(p.lf.size() - 4) + p.ref_c + p.rf.substr(0, 4);
            ok = add_seed_8(p1, i) && add_seed_8(p3, i) && add_seed_8(p2a, i) && add_seed_8(p2r, i);
        }
        if (!ok) fallback_probes.push_back(i);
    }

    struct Counts {
        uint64_t leg_ex_alt = 0, leg_fz_alt = 0, leg_ex_ref = 0;
        uint64_t comp_ex_alt = 0, comp_fz_alt = 0, comp_ref = 0, comp_amb = 0;
        std::unordered_set<std::string> f_leg_fz, f_ex_alt, f_fz_alt, f_ref, f_amb;
    };
    std::vector<Counts> cnts(n_p);

    std::vector<uint32_t> seen_epoch(n_p, 0);
    uint32_t cur_epoch = 0;
    std::vector<uint32_t> cands;
    cands.reserve(64);

    std::string h, seq, pl, q;
    while (std::getline(std::cin, h)) {
        if (!std::getline(std::cin, seq)) break;
        if (!std::getline(std::cin, pl)) break;
        if (!std::getline(std::cin, q)) break;
        upper_inplace(seq);

        ++cur_epoch;
        if (cur_epoch == 0) {
            std::fill(seen_epoch.begin(), seen_epoch.end(), 0);
            cur_epoch = 1;
        }
        cands.clear();
        for (uint32_t fp : fallback_probes) {
            seen_epoch[fp] = cur_epoch;
            cands.push_back(fp);
        }
        if (seq.size() >= 8) {
            const char* data = seq.data();
            const size_t n = seq.size();
            uint32_t code = 0;
            int valid = 0;
            for (size_t i = 0; i < n; ++i) {
                uint32_t v = 0;
                switch (data[i]) {
                    case 'A': v = 0; ++valid; break;
                    case 'C': v = 1; ++valid; break;
                    case 'G': v = 2; ++valid; break;
                    case 'T': v = 3; ++valid; break;
                    default:  valid = 0; code = 0; continue;
                }
                code = ((code << 2) | v) & 0xFFFFu;
                if (valid >= 8) {
                    const auto& hits = seed_tbl[code];
                    for (uint32_t pidx : hits) {
                        if (seen_epoch[pidx] != cur_epoch) {
                            seen_epoch[pidx] = cur_epoch;
                            cands.push_back(pidx);
                        }
                    }
                }
            }
        }
        if (cands.empty()) continue;

        std::string seq_rc = revcomp(seq);
        std::string qn;
        bool qn_ready = false;
        auto get_qn = [&]() -> const std::string& {
            if (!qn_ready) {
                qn = norm_qname(h);
                qn_ready = true;
            }
            return qn;
        };

        for (uint32_t pidx : cands) {
            const auto& pr = probes[pidx];
            auto& ct = cnts[pidx];
            if (also_legacy) {
                if (seq.find(pr.alt_f) != std::string::npos || seq.find(pr.alt_r) != std::string::npos) {
                    ++ct.leg_ex_alt;
                    ++ct.leg_fz_alt;
                    ct.f_leg_fz.insert(get_qn());
                } else if (seq.find(pr.ref_f) != std::string::npos || seq.find(pr.ref_r) != std::string::npos) {
                    ++ct.leg_ex_ref;
                } else if (best_flank_mm_bidir(seq, seq_rc, pr.lf, pr.alt_c, pr.rf, max_mm) <= max_mm) {
                    ++ct.leg_fz_alt;
                    ct.f_leg_fz.insert(get_qn());
                }
            }
            int c_fz = classify_comp(seq, seq_rc, pr, max_mm);
            if (c_fz == 1) {
                ++ct.comp_fz_alt;
                ct.f_fz_alt.insert(get_qn());
            } else if (c_fz == 2) {
                ++ct.comp_ref;
                ct.f_ref.insert(get_qn());
            } else if (c_fz == 3) {
                ++ct.comp_amb;
                ct.f_amb.insert(get_qn());
            }
            if (max_mm > 0) {
                if (c_fz == 1 || c_fz == 3) {
                    int c_ex = classify_comp(seq, seq_rc, pr, 0);
                    if (c_ex == 1) {
                        ++ct.comp_ex_alt;
                        ct.f_ex_alt.insert(get_qn());
                    }
                }
            } else if (c_fz == 1) {
                ++ct.comp_ex_alt;
                ct.f_ex_alt.insert(get_qn());
            }
        }
    }

    for (size_t i = 0; i < n_p; ++i) {
        const auto& ct = cnts[i];
        uint64_t clean_ex_f = 0, clean_fz_f = 0;
        for (const auto& qid : ct.f_ex_alt) {
            if (ct.f_ref.find(qid) == ct.f_ref.end() && ct.f_amb.find(qid) == ct.f_amb.end()) ++clean_ex_f;
        }
        for (const auto& qid : ct.f_fz_alt) {
            if (ct.f_ref.find(qid) == ct.f_ref.end() && ct.f_amb.find(qid) == ct.f_amb.end()) ++clean_fz_f;
        }
        std::cout << probes[i].eid << '\t'
                  << ct.leg_ex_alt << '\t' << ct.leg_fz_alt << '\t' << ct.leg_ex_ref << '\t' << ct.f_leg_fz.size() << '\t'
                  << ct.comp_ex_alt << '\t' << ct.comp_fz_alt << '\t' << ct.comp_ref << '\t' << ct.comp_amb << '\t'
                  << clean_ex_f << '\t' << clean_fz_f << '\n';
    }
    return 0;
}
