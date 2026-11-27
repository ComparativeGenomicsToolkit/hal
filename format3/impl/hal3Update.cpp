/*
 * HAL format 3: changing an alignment's genomes.  See hal3Update.h.
 */
#include "hal3Update.h"
#include "hal3Liftover.h"
#include "hal3Likelihood.h"
#include "liftmap.h"
#include "twobit64.h"

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <functional>
#include <set>
#include <stdexcept>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

using namespace std;

namespace hal3 {

namespace {

typedef vector<pair<string, int64_t>> SeqTable;

struct LmapGuard {
    lmap_file *f = nullptr;
    ~LmapGuard() {
        if (f) lmap_close(f);
    }
};

lmap_file *openHgn(const Store &store, const string &member) {
    if (!store.has(member)) throw runtime_error(store.path() + " has no " + member);
    lmap_file *f = lmap_open_io(store.openMember(member), 1);
    if (!f) throw runtime_error("cannot read " + member + " of " + store.path());
    return f;
}

SeqTable table(lmap_file *f, int axis) {
    SeqTable t;
    for (uint32_t i = 0; i < lmap_n_members(f, axis); i++) {
        const lmap_member *m = lmap_member_at(f, axis, i);
        t.push_back({m->name, (int64_t)m->length});
    }
    return t;
}

string meta(lmap_file *f, const char *key) {
    const char *v = lmap_meta_get(f, key);
    return v ? v : "";
}

/* Does the genome file f fit genome `name` with parent `parent` ("" for the root)? */
bool fits(lmap_file *f, const string &name, const string &parent) {
    if (meta(f, "hal.genome") != name || meta(f, "hal.parent") != parent) return false;
    lmap_file_stats st;
    lmap_get_stats(f, &st);
    bool branch = st.runs > 0 || lmap_n_members(f, 1) > 0;
    return parent.empty() ? !branch : true;
}

typedef map<string, pair<bool, string>> MetaEdits;   /* hal.meta.KEY: set, or (false) removed */

/* Would the edits change genome file f's metadata? */
bool changesMeta(lmap_file *f, const MetaEdits &edits) {
    for (auto &kv : edits) {
        const char *v = lmap_meta_get(f, ("hal.meta." + kv.first).c_str());
        if (kv.second.first ? !v || kv.second.second != v : v != nullptr) return true;
    }
    return false;
}

/* A copy of genome file src for genome `name` with parent `parent`: the names in its
 * metadata changed, and for the root ("" parent) its branch dropped.  runs: the branch's
 * runs instead of src's, in child order.  edits: changes to its hal.meta.* keys. */
void rewriteHgn(lmap_file *src, const string &name, const string &parent, const string &out,
                const vector<lmap_hit> *runs = nullptr, const MetaEdits *edits = nullptr) {
    lmap_builder *b = lmap_builder_open(out.c_str(), HGN_PROFILE, 0, nullptr);
    if (!b) throw runtime_error("cannot write " + out);
    auto ok = [&](int rc) {
        if (rc < 0) {
            string e = lmap_builder_error(b);
            lmap_builder_abort(b);
            throw runtime_error(out + ": " + e);
        }
    };
    ok(lmap_builder_set_params(b, 8192, 1000000, LMAP_CODEC_DEFLATE));
    ok(lmap_builder_set_order(b, LMAP_ORDER_A));
    ok(lmap_builder_set_presorted(b, 1));
    for (uint32_t i = 0; i < lmap_meta_count(src); i++) {
        const char *k, *v;
        if (lmap_meta_at(src, i, &k, &v) != 0) continue;
        string key = k;
        if (key == "hal.genome" || key == "hal.parent" || key == "axis.a" || key == "axis.b") continue;
        if (edits && key.compare(0, 9, "hal.meta.") == 0 && edits->count(key.substr(9))) continue;
        ok(lmap_builder_set_meta(b, k, v));
    }
    if (edits)
        for (auto &kv : *edits)
            if (kv.second.first) ok(lmap_builder_set_meta(b, ("hal.meta." + kv.first).c_str(), kv.second.second.c_str()));
    ok(lmap_builder_set_meta(b, "axis.a", ("genome " + name).c_str()));
    ok(lmap_builder_set_meta(b, "hal.genome", name.c_str()));
    if (!parent.empty()) {
        ok(lmap_builder_set_meta(b, "axis.b", ("genome " + parent).c_str()));
        ok(lmap_builder_set_meta(b, "hal.parent", parent.c_str()));
    }
    for (uint32_t i = 0; i < lmap_n_members(src, 0); i++) {
        const lmap_member *m = lmap_member_at(src, 0, i);
        ok(lmap_builder_add_member(b, 0, m->name, m->length));
    }
    if (!parent.empty()) {
        for (uint32_t i = 0; i < lmap_n_members(src, 1); i++) {
            const lmap_member *m = lmap_member_at(src, 1, i);
            ok(lmap_builder_add_member(b, 1, m->name, m->length));
        }
        if (runs)
            for (const lmap_hit &h : *runs) ok(lmap_builder_add_run(b, h.a_member, h.b_member, h.a, h.b, h.len, h.strand));
        for (uint32_t i = 0; !runs && i < lmap_n_members(src, 0); i++) {
            lmap_cursor *c = lmap_cursor_open(src, 0, i, nullptr, 0, 0);
            if (!c) ok(-1);
            lmap_hit h;
            int rc = lmap_cursor_seek(c, 0, (int64_t)lmap_member_at(src, 0, i)->length);
            while (rc == 0 && (rc = lmap_cursor_next(c, &h)) == 1) {
                rc = lmap_builder_add_run(b, h.a_member, h.b_member, h.a, h.b, h.len, h.strand);
                if (rc < 0) break;
                rc = 0;
            }
            lmap_cursor_close(c);
            ok(rc);
        }
    }
    lmap_build_stats st;
    if (lmap_builder_close(b, &st) != 0) throw runtime_error(out + ": " + st.error);
}

/* The runs of genome file f's branch, only the canonical copy of each parent base (see
 * Update::removeDupes); what was dropped goes to the log. */
vector<lmap_hit> canonicalRuns(lmap_file *f, const string &genome, vector<string> &log) {
    vector<lmap_hit> runs;
    vector<int64_t> starts;
    int64_t at = 0, before = 0, after = 0;
    for (uint32_t i = 0; i < lmap_n_members(f, 0); i++) {
        starts.push_back(at);
        int64_t len = (int64_t)lmap_member_at(f, 0, i)->length;
        at += len;
        unique_ptr<lmap_cursor, void (*)(lmap_cursor *)> c(lmap_cursor_open(f, 0, i, nullptr, 0, 0), lmap_cursor_close);
        if (!c) throw runtime_error("cannot read the genome file of " + genome);
        lmap_hit h;
        int rc = lmap_cursor_seek(c.get(), 0, len);
        while (rc == 0 && (rc = lmap_cursor_next(c.get(), &h)) == 1) {
            rc = 0;
            runs.push_back(h);
            before += h.len;
        }
        if (rc != 0) throw runtime_error("cannot read the genome file of " + genome);
    }
    size_t nBefore = runs.size();
    keepCanonical(runs, starts);
    for (const lmap_hit &h : runs) after += h.len;
    log.push_back("kept the canonical copy of each parent base in " + genome + ": " + to_string(before - after) + " of " +
                  to_string(before) + " aligned bases now unaligned (" + to_string(nBefore) + " runs, now " +
                  to_string(runs.size()) + ")");
    return runs;
}

/* A scratch directory beside path, removed with its contents. */
struct ScratchDir {
    string dir;
    explicit ScratchDir(const string &path) : dir(path + ".update-tmp") {
        if (mkdir(dir.c_str(), 0777) != 0)
            throw runtime_error("cannot create " + dir + (errno == EEXIST ? " (left by an interrupted update? remove it)" : ""));
    }
    ~ScratchDir() {
        for (const string &f : files) unlink(f.c_str());
        rmdir(dir.c_str());
    }
    string file(const string &stem) {
        files.push_back(dir + "/" + stem);
        return files.back();
    }
    vector<string> files;
};
}

lmap_io *Update::openSource(const Source &s) {
    if (s.store) return s.store->openMember(s.member);
    lmap_io *io = lmap_io_open_file(s.member.c_str());
    if (!io) throw runtime_error("cannot read " + s.member + ": " + strerror(errno));
    return io;
}

bool Update::sourceExists(const Source &s) { return s.store ? s.store->has(s.member) : access(s.member.c_str(), R_OK) == 0; }

/* ---------------------------------------------------------------- the model */

Update::Update(const string &path) : _path(path) {
    _in = Store::open(path);
    _manifest = Manifest::parse(_in->read(MANIFEST_NAME), path);
    _meta = _manifest.meta;
    for (const GenomeEntry &e : _manifest.genomes) {
        Node n;
        n.name = e.name;
        n.parent = e.parent;
        n.branchLength = e.branchLength;
        n.hgn = Source{_in.get(), e.hgnPath};
        n.dna = Source{_in.get(), e.dnaPath};
        for (const MemberRef &m : e.members) n.members[m.role] = Source{_in.get(), m.path};
        _nodes[e.name] = n;
        if (e.parent.empty()) _root = e.name;
    }
    for (const GenomeEntry &e : _manifest.genomes)
        if (!e.parent.empty()) need(e.parent).children.push_back(e.name);
}

Update::~Update() {}

Update::Node &Update::need(const string &name) {
    auto it = _nodes.find(name);
    if (it == _nodes.end()) throw runtime_error("no genome " + name + " in the alignment being updated");
    return it->second;
}

void Update::changedBelow(const string &genome) {
    for (string x = genome; !x.empty();) {
        auto it = _nodes.find(x);
        if (it == _nodes.end()) break;
        _changedBelow.insert(x);
        x = it->second.parent;
    }
}

void Update::detach(const string &name) {
    Node &n = need(name);
    auto p = _nodes.find(n.parent);
    if (p != _nodes.end()) {
        auto &ch = p->second.children;
        ch.erase(std::remove(ch.begin(), ch.end(), name), ch.end());
    }
}

void Update::dropSubtree(const string &name) {
    vector<string> children = need(name).children;
    for (const string &c : children) dropSubtree(c);
    _nodes.erase(name);
}

void Update::remove(const vector<string> &genomes) {
    for (const string &g : genomes) {
        changedBelow(need(g).parent);
        detach(g);
        _nodes.erase(g);
        if (g == _root) _root.clear();
        _treeChanged = _branchesChanged = true;
        _log.push_back("removed " + g);
    }
}

void Update::prune(const string &genome) {
    changedBelow(need(genome).parent);
    detach(genome);
    size_t before = _nodes.size();
    dropSubtree(genome);
    if (_nodes.find(_root) == _nodes.end()) _root.clear();
    _treeChanged = _branchesChanged = true;
    _log.push_back("pruned " + genome + " (" + to_string(before - _nodes.size()) + " genomes)");
}

void Update::extract(const string &genome) {
    Node &g = need(genome);
    set<string> keepSet;
    vector<string> stack{genome};
    while (!stack.empty()) {
        string n = stack.back();
        stack.pop_back();
        keepSet.insert(n);
        for (const string &c : need(n).children) stack.push_back(c);
    }
    size_t before = _nodes.size();
    for (auto it = _nodes.begin(); it != _nodes.end();) it = keepSet.count(it->first) ? next(it) : _nodes.erase(it);
    g.parent.clear();
    g.branchLength = -1;
    _root = genome;
    _treeChanged = _branchesChanged = true;
    _log.push_back("extracted the subtree of " + genome + " (" + to_string(_nodes.size()) + " genomes kept, " +
                   to_string(before - _nodes.size()) + " removed)");
}

void Update::keep(const vector<string> &genomes) {
    if (genomes.empty()) throw runtime_error("--keep needs genomes");
    auto path = [&](const string &g) {   /* g, its parent, ... up to the root */
        vector<string> p;
        for (string x = g; !x.empty(); x = need(x).parent) {
            p.push_back(x);
            if (_nodes.find(need(x).parent) == _nodes.end()) break;
        }
        return p;
    };
    vector<string> first = path(genomes[0]);
    string lca = genomes[0];
    for (const string &g : genomes) {
        vector<string> p = path(g);
        set<string> ps(p.begin(), p.end());
        auto it = find_if(first.begin(), first.end(), [&](const string &x) { return ps.count(x) > 0; });
        if (it == first.end()) throw runtime_error("--keep: " + g + " is not in the same tree as " + genomes[0]);
        if (find(first.begin(), first.end(), lca) < it) lca = *it;
    }
    set<string> keepSet;
    for (const string &g : genomes)
        for (const string &x : path(g)) {
            keepSet.insert(x);
            if (x == lca) break;
        }
    size_t before = _nodes.size();
    for (auto it = _nodes.begin(); it != _nodes.end();) it = keepSet.count(it->first) ? next(it) : _nodes.erase(it);
    vector<string> lost;
    for (auto &n : _nodes) {
        auto &ch = n.second.children;
        size_t had = ch.size();
        ch.erase(std::remove_if(ch.begin(), ch.end(), [&](const string &c) { return !keepSet.count(c); }), ch.end());
        if (ch.size() != had) lost.push_back(n.first);
    }
    Node &root = need(lca);
    root.parent.clear();
    root.branchLength = -1;
    _root = lca;
    for (const string &g : lost) changedBelow(g);
    _treeChanged = _branchesChanged = true;
    _log.push_back("kept " + to_string(_nodes.size()) + " genomes (the spanning tree of " + to_string(genomes.size()) +
                   ", rooted at " + lca + "), removed " + to_string(before - _nodes.size()));
}

void Update::graft(const string &donorPath) {
    _donors.push_back(Store::open(donorPath));
    const Store *d = _donors.back().get();
    Manifest m = Manifest::parse(d->read(MANIFEST_NAME), donorPath);
    if (m.genomes.empty()) throw runtime_error(donorPath + " has no genomes");
    const string &r = m.genomes[0].name;
    need(r);
    int added = 0;
    for (size_t i = 1; i < m.genomes.size(); i++) {
        const GenomeEntry &e = m.genomes[i];
        if (_nodes.count(e.name)) throw runtime_error("--graft: genome " + e.name + " of " + donorPath + " is already here");
        Node n;
        n.name = e.name;
        n.parent = e.parent;
        n.branchLength = e.branchLength;
        n.hgn = Source{d, e.hgnPath};
        n.dna = Source{d, e.dnaPath};
        for (const MemberRef &mr : e.members) n.members[mr.role] = Source{d, mr.path};
        _nodes[e.name] = n;
        need(e.parent).children.push_back(e.name);
        added++;
    }
    changedBelow(r);
    _treeChanged = _branchesChanged = true;
    _log.push_back("grafted " + to_string(added) + " genomes of " + donorPath + " below " + r);
}

void Update::replace(const string &donorPath, const vector<string> &genomes) {
    _donors.push_back(Store::open(donorPath));
    const Store *d = _donors.back().get();
    Manifest m = Manifest::parse(d->read(MANIFEST_NAME), donorPath);
    for (const string &g : genomes) {
        Node &n = need(g);
        const GenomeEntry *e = m.find(g);
        if (!e) throw runtime_error("--replace: " + donorPath + " has no genome " + g);
        if (e->parent.empty() && !n.parent.empty())
            throw runtime_error("--replace: " + g + " is the root of " + donorPath + ", so its file has no branch to put it below " +
                                n.parent);
        changedBelow(g);   /* its likelihoods come from the donor's subtree now */
        if (n.removeDupes) _log.push_back("--removeDupes does not apply to the replacement of " + g);
        if (!n.meta.empty()) _log.push_back("metadata set for " + g + " before it was replaced does not apply");
        n.removeDupes = false;
        n.meta.clear();
        n.hgn = Source{d, e->hgnPath};
        n.dna = Source{d, e->dnaPath};
        for (auto &kv : n.members)
            if (!e->member(kv.first)) _log.push_back("dropped the " + kv.first + " member of " + g + " (" + donorPath + " has none)");
        n.members.clear();
        for (const MemberRef &mr : e->members) n.members[mr.role] = Source{d, mr.path};
        _branchesChanged = true;
        if (e->parent != n.parent) {
            /* the donor places it elsewhere: move it there */
            detach(g);
            n.parent = e->parent;
            auto p = _nodes.find(e->parent);
            if (p != _nodes.end()) p->second.children.push_back(g);
            changedBelow(e->parent);
            _treeChanged = true;
        }
        if (e->branchLength != n.branchLength) _treeChanged = true;
        n.branchLength = e->branchLength;
        _log.push_back("replaced " + g + " from " + donorPath);
    }
}

void Update::rename(const string &from, const string &to) {
    if (_nodes.count(to)) throw runtime_error("--rename: there is already a genome " + to);
    Node n = need(from);
    detach(from);
    _nodes.erase(from);
    n.name = to;
    auto p = _nodes.find(n.parent);
    if (p != _nodes.end()) p->second.children.push_back(to);
    for (const string &c : n.children)
        if (_nodes.count(c)) _nodes[c].parent = to;
    _nodes[to] = n;
    if (_root == from) _root = to;
    if (_changedBelow.erase(from)) _changedBelow.insert(to);
    _treeChanged = true;
    _log.push_back("renamed " + from + " to " + to);
}

void Update::removeDupes(const string &genome) {
    Node &n = need(genome);
    if (n.parent.empty()) throw runtime_error("--removeDupes: " + genome + " is the root");
    n.removeDupes = true;
    changedBelow(n.parent);
    _branchesChanged = true;
    _log.push_back("only the canonical copy of each parent base will stay aligned in " + genome);
}

void Update::setMeta(const string &key, const string &value) {
    if (key.empty()) throw runtime_error("--meta: an empty key");
    _meta[key] = value;
    _log.push_back("set the metadata " + key);
}

void Update::unsetMeta(const string &key) {
    if (!_meta.erase(key)) throw runtime_error("--unsetMeta: the alignment has no metadata " + key);
    _log.push_back("removed the metadata " + key);
}

void Update::setGenomeMeta(const string &genome, const string &key, const string &value) {
    if (key.empty()) throw runtime_error("--genomeMeta: an empty key");
    need(genome).meta[key] = {true, value};
    _log.push_back("set the metadata " + key + " of " + genome);
}

void Update::unsetGenomeMeta(const string &genome, const string &key) {
    Node &n = need(genome);
    auto it = n.meta.find(key);
    bool has = it != n.meta.end() ? it->second.first : false;
    if (it == n.meta.end()) {
        LmapGuard f;
        f.f = openHgn(*n.hgn.store, n.hgn.member);
        has = lmap_meta_get(f.f, ("hal.meta." + key).c_str()) != nullptr;
    }
    if (!has) throw runtime_error("--unsetGenomeMeta: " + genome + " has no metadata " + key);
    n.meta[key] = {false, ""};
    _log.push_back("removed the metadata " + key + " of " + genome);
}

void Update::setBranchLength(const string &genome, double length) {
    Node &n = need(genome);
    if (n.parent.empty()) throw runtime_error("--branchLength: " + genome + " is the root");
    if (length != n.branchLength) {
        changedBelow(n.parent);
        _treeChanged = _branchesChanged = true;
    }
    n.branchLength = length;
    _log.push_back("branch length of " + genome + " set to " + fmtLength(length));
}

void Update::setMember(const string &genome, const string &role, const string &file) {
    if (!validMemberRole(role)) throw runtime_error("bad member role '" + role + "' (lower-case letters, digits and _)");
    need(genome).members[role] = Source{nullptr, file};
    _log.push_back("set the " + role + " member of " + genome + " from " + file);
}

void Update::dropMember(const string &genome, const string &role) {
    if (need(genome).members.erase(role)) _log.push_back("dropped the " + role + " member of " + genome);
}

void Update::setDna(const string &genome, const string &file) {
    need(genome).dna = Source{nullptr, file};
    _log.push_back("set the DNA of " + genome + " from " + file);
}

vector<string> Update::preorder() const {
    vector<string> out, stack;
    if (!_root.empty()) stack.push_back(_root);
    while (!stack.empty()) {
        string g = stack.back();
        stack.pop_back();
        out.push_back(g);
        const Node &n = _nodes.at(g);
        for (auto c = n.children.rbegin(); c != n.children.rend(); ++c)
            if (_nodes.count(*c)) stack.push_back(*c);
    }
    return out;
}

string Update::newick() const {
    function<string(const string &)> rec = [&](const string &g) -> string {
        const Node &n = _nodes.at(g);
        string s;
        vector<string> kids;
        for (const string &c : n.children)
            if (_nodes.count(c)) kids.push_back(rec(c));
        if (!kids.empty()) {
            s = "(";
            for (size_t i = 0; i < kids.size(); i++) s += (i ? "," : "") + kids[i];
            s += ")";
        }
        s += quoteNewick(g);
        if (!n.parent.empty() && n.branchLength >= 0) s += ":" + fmtLength(n.branchLength);
        return s;
    };
    return rec(_root) + ";";
}

/* ---------------------------------------------------------------- checking */

vector<string> Update::check() {
    vector<string> problems;
    vector<string> roots;
    for (auto &kv : _nodes)
        if (kv.second.parent.empty()) roots.push_back(kv.first);
    if (roots.size() != 1) {
        string r;
        for (const string &x : roots) r += " " + x;
        problems.push_back(roots.empty() ? "no root" : "more than one root:" + r);
        return problems;
    }
    _root = roots[0];
    vector<string> order = preorder();
    if (order.size() != _nodes.size()) {
        for (auto &kv : _nodes)
            if (find(order.begin(), order.end(), kv.first) == order.end())
                problems.push_back(kv.first + ": its parent " + kv.second.parent + " is not in the result");
        return problems;
    }
    /* each genome's parent table against its parent's own table */
    map<string, SeqTable> own;
    for (const string &g : order) {
        const Node &n = _nodes.at(g);
        LmapGuard f;
        try {
            f.f = openHgn(*n.hgn.store, n.hgn.member);
        } catch (exception &e) {
            problems.push_back(g + ": " + e.what());
            continue;
        }
        own[g] = table(f.f, 0);
        if (n.parent.empty()) continue;
        if (!own.count(n.parent)) continue;   /* the parent's own file failed: reported already */
        if (table(f.f, 1) != own[n.parent]) {
            if (lmap_n_members(f.f, 1) == 0)
                problems.push_back(g + ": its genome file has no branch (it was a root), so it cannot go below " + n.parent);
            else
                problems.push_back(g + ": its genome file maps it to a parent whose sequences are not " + n.parent + "'s");
        }
    }
    /* DNA against the sequence table */
    for (const string &g : order) {
        const Node &n = _nodes.at(g);
        if (n.dna.member.empty() || !own.count(g)) continue;
        if (!sourceExists(n.dna)) {
            problems.push_back(g + ": " + n.dna.member + " is missing");
            continue;
        }
        lmap_io *io = openSource(n.dna);
        tb_file *t = tb_open_io(io, 1);
        if (!t) {
            lmap_io_close(io);
            problems.push_back(g + ": cannot read " + n.dna.member);
            continue;
        }
        const SeqTable &st = own[g];
        bool same = tb_n_seqs(t) == st.size();
        for (uint32_t i = 0; same && i < st.size(); i++) same = st[i].first == tb_name(t, i) && tb_length(t, i) == st[i].second;
        tb_close(t);
        if (!same) problems.push_back(g + ": its DNA does not match its sequence table");
    }
    /* members: there; likelihoods for the genome's own sequences */
    for (const string &g : order) {
        const Node &n = _nodes.at(g);
        for (auto &kv : n.members) {
            if (!sourceExists(kv.second)) {
                problems.push_back(g + ": its " + kv.first + " member " + kv.second.member + " is missing");
                continue;
            }
            if (kv.first == "lik" && n.dna.member.empty()) problems.push_back(g + ": has likelihoods but no DNA (they are relative to its bases)");
            if (kv.first != "lik" || !own.count(g)) continue;
            try {
                unique_ptr<LikFile> lf = LikFile::open(openSource(kv.second), true, kv.second.member);
                const SeqTable &st = own[g];
                bool same = lf->numSequences() == st.size();
                for (uint32_t i = 0; same && i < st.size(); i++)
                    same = lf->sequenceName(i) == st[i].first && lf->sequenceLength(i) == st[i].second;
                if (!same) problems.push_back(g + ": its likelihoods are not for its sequences");
            } catch (exception &e) {
                problems.push_back(g + ": " + e.what());
            }
        }
    }
    set<string> paths;
    for (const NamedFile &f : finalManifest().files())
        if (!paths.insert(f.path).second) problems.push_back(f.path + " would be named twice");
    if (problems.empty()) staleNotes();
    return problems;
}

void Update::staleNotes() {
    for (const string &g : preorder()) {
        const Node &n = _nodes.at(g);
        auto it = n.members.find("lik");
        if (it == n.members.end()) continue;
        string kind;
        try {
            kind = LikFile::open(openSource(it->second), true, it->second.member)->meta("kind");
        } catch (exception &) {
            continue;   /* check() reported it */
        }
        if (kind == "subtree" && _changedBelow.count(g))
            _log.push_back("note: the subtree likelihoods of " + g + " are out of date (the alignment below it changed)");
        else if (kind == "posterior" && _branchesChanged)
            _log.push_back("note: the posterior likelihoods of " + g + " are out of date (the tree changed)");
    }
}

/* ---------------------------------------------------------------- writing */

Manifest Update::finalManifest() const {
    Manifest m;
    m.newick = _treeChanged ? newick() : _manifest.newick;
    m.meta = _meta;
    for (const string &g : preorder()) {
        const Node &n = _nodes.at(g);
        GenomeEntry e;
        e.name = g;
        e.parent = n.parent;
        e.branchLength = n.parent.empty() ? -1 : n.branchLength;
        e.hgnPath = "genomes/" + genomeFileStem(g) + ".hgn";
        if (!n.dna.member.empty()) e.dnaPath = "genomes/" + genomeFileStem(g) + ".2bit";
        for (auto &kv : n.members) {
            MemberRef mr;
            mr.role = kv.first;
            mr.path = "genomes/" + genomeFileStem(g) + memberExtension(kv.first);
            e.members.push_back(mr);
        }
        m.genomes.push_back(e);
    }
    return m;
}

namespace {
string problemsText(const vector<string> &p) {
    string s = "the result would not be a valid alignment:";
    for (const string &x : p) s += "\n  " + x;
    return s;
}
}

void Update::write(const string &out, bool directory) {
    vector<string> p = check();
    if (!p.empty()) throw runtime_error(problemsText(p));
    struct stat st;
    if (stat(out.c_str(), &st) == 0) throw runtime_error(out + " already exists");
    Manifest m = finalManifest();
    ScratchDir scratch(out);
    unique_ptr<PackWriter> w;
    if (directory) {
        for (const string &d : {out, out + "/genomes"})
            if (mkdir(d.c_str(), 0777) != 0) throw runtime_error("cannot create " + d + ": " + strerror(errno));
    } else {
        w = PackWriter::create(out);
    }
    auto put = [&](const string &member, lmap_io *io, uint64_t *bytes) -> uint32_t {
        if (w) {
            *bytes = (uint64_t)lmap_io_size(io);
            return w->putIo(member, io);
        }
        return copyToFile(io, out + "/" + member, bytes);
    };
    for (GenomeEntry &e : m.genomes) {
        const Node &n = _nodes.at(e.name);
        LmapGuard f;
        f.f = openHgn(*n.hgn.store, n.hgn.member);
        SeqTable t = table(f.f, 0);
        e.numSequences = t.size();
        e.length = 0;
        for (auto &s : t) e.length += (uint64_t)s.second;
        lmap_io *io;
        if (!n.removeDupes && !changesMeta(f.f, n.meta) && fits(f.f, e.name, e.parent)) {
            io = n.hgn.store->openMember(n.hgn.member);
        } else {
            string tmp = scratch.file(genomeFileStem(e.name) + ".hgn");
            vector<lmap_hit> runs;
            if (n.removeDupes && !e.parent.empty()) runs = canonicalRuns(f.f, e.name, _log);
            rewriteHgn(f.f, e.name, e.parent, tmp, n.removeDupes ? &runs : nullptr, &n.meta);
            io = lmap_io_open_file(tmp.c_str());
            _log.push_back("rewrote the genome file of " + e.name);
        }
        e.hgnCrc = put(e.hgnPath, io, &e.hgnBytes);
        lmap_io_close(io);
        if (!e.dnaPath.empty()) {
            io = openSource(n.dna);
            e.dnaCrc = put(e.dnaPath, io, &e.dnaBytes);
            lmap_io_close(io);
        }
        for (MemberRef &mr : e.members) {
            io = openSource(n.members.at(mr.role));
            mr.crc = put(mr.path, io, &mr.bytes);
            lmap_io_close(io);
        }
    }
    if (w) {
        w->putBytes(MANIFEST_NAME, m.text());
        w->commit();
    } else {
        m.write(out + "/" + MANIFEST_NAME);
    }
}

void Update::writeInPlace() {
    vector<string> p = check();
    if (!p.empty()) throw runtime_error(problemsText(p));
    Manifest m = finalManifest();
    ScratchDir scratch(_path);
    /* what each member was in the input, to leave unchanged members alone */
    map<string, NamedFile> before;
    for (const NamedFile &f : _manifest.files()) before[f.path] = f;
    unique_ptr<PackWriter> w;
    if (_in->isPack()) w = PackWriter::update(_path);
    vector<pair<string, string>> renames;   /* directory: temp file -> member path */
    auto put = [&](const string &member, lmap_io *io, uint64_t *bytes) -> uint32_t {
        if (w) {
            *bytes = (uint64_t)lmap_io_size(io);
            return w->putIo(member, io);
        }
        string tmp = scratch.file(to_string(renames.size()) + ".new");
        uint32_t c = copyToFile(io, tmp, bytes);
        renames.push_back({tmp, _path + "/" + member});
        return c;
    };
    /* a file that is only copied (DNA, members): as it is, under a new name, or anew */
    auto plain = [&](const Source &src, const string &path, uint64_t *bytes, uint32_t *crc) {
        bool input = src.store == _in.get();
        auto was = before.find(path);
        auto from = input ? before.find(src.member) : before.end();
        if (input && src.member == path && was != before.end()) {
            *bytes = was->second.bytes;
            *crc = was->second.crc;
        } else if (w && from != before.end()) {
            w->link(src.member, path);
            *bytes = from->second.bytes;
            *crc = from->second.crc;
        } else {
            lmap_io *io = openSource(src);
            *crc = put(path, io, bytes);
            lmap_io_close(io);
        }
    };
    set<string> finalMembers{MANIFEST_NAME};
    for (const NamedFile &f : m.files()) finalMembers.insert(f.path);
    for (GenomeEntry &e : m.genomes) {
        const Node &n = _nodes.at(e.name);
        LmapGuard f;
        f.f = openHgn(*n.hgn.store, n.hgn.member);
        SeqTable t = table(f.f, 0);
        e.numSequences = t.size();
        e.length = 0;
        for (auto &s : t) e.length += (uint64_t)s.second;
        bool fit = !n.removeDupes && !changesMeta(f.f, n.meta) && fits(f.f, e.name, e.parent);
        /* unchanged: the input's own member, under its own name, as it is */
        auto was = before.find(e.hgnPath);
        auto from = before.find(n.hgn.member);
        if (fit && n.hgn.store == _in.get() && n.hgn.member == e.hgnPath && was != before.end()) {
            e.hgnBytes = was->second.bytes;
            e.hgnCrc = was->second.crc;
        } else if (w && fit && n.hgn.store == _in.get() && from != before.end()) {
            w->link(n.hgn.member, e.hgnPath);
            e.hgnBytes = from->second.bytes;
            e.hgnCrc = from->second.crc;
        } else {
            lmap_io *io;
            if (fit) {
                io = n.hgn.store->openMember(n.hgn.member);
            } else {
                string tmp = scratch.file(genomeFileStem(e.name) + ".hgn");
                vector<lmap_hit> runs;
                if (n.removeDupes && !e.parent.empty()) runs = canonicalRuns(f.f, e.name, _log);
                rewriteHgn(f.f, e.name, e.parent, tmp, n.removeDupes ? &runs : nullptr, &n.meta);
                io = lmap_io_open_file(tmp.c_str());
                _log.push_back("rewrote the genome file of " + e.name);
            }
            e.hgnCrc = put(e.hgnPath, io, &e.hgnBytes);
            lmap_io_close(io);
        }
        if (!e.dnaPath.empty()) plain(n.dna, e.dnaPath, &e.dnaBytes, &e.dnaCrc);
        for (MemberRef &mr : e.members) plain(n.members.at(mr.role), mr.path, &mr.bytes, &mr.crc);
    }
    if (w) {
        for (const string &member : w->members())
            if (!finalMembers.count(member)) w->remove(member);
        w->putBytes(MANIFEST_NAME, m.text());
        w->commit();
        return;
    }
    /* a directory: new files into place, then the manifest, then what is no longer named */
    for (auto &r : renames)
        if (::rename(r.first.c_str(), r.second.c_str()) != 0)
            throw runtime_error("cannot rename " + r.first + " to " + r.second + ": " + strerror(errno));
    m.write(_path + "/" + MANIFEST_NAME);
    for (const string &member : _in->members())
        if (!finalMembers.count(member)) unlink((_path + "/" + member).c_str());
}
}
