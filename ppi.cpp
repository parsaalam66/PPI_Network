// PPI Network Explorer (Graph, Adjacency List, Union-Find, Max-Heap, BFS)
// Build: g++ -std=c++17 ppi.cpp -o ppi.exe -mwindows -lcomdlg32 -lgdi32
#include <windows.h>
#include <commdlg.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <queue>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;

struct DSU {
    vector<int> parent, sz;
    void add() { parent.push_back((int)parent.size()); sz.push_back(1); }
    int find(int x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];  // path compression
        return x;
    }
    void unite(int a, int b) {
        a = find(a); b = find(b);
        if (a == b) return;
        if (sz[a] < sz[b]) swap(a, b);  // union by size
        parent[b] = a; sz[a] += sz[b];
    }
};

struct Network {
    unordered_map<string, int> id;
    vector<string> name;
    vector<unordered_set<int>> adj;  // adjacency list
    vector<bool> alive;
    DSU dsu;
    size_t edges = 0;
    bool dirty = false;  // Union-Find cannot delete, so rebuild after removal

    int get(const string& s) { auto it = id.find(s); return it == id.end() ? -1 : it->second; }
    int addProtein(const string& s) {
        int i = get(s);
        if (i >= 0) return i;
        i = (int)name.size();
        id[s] = i; name.push_back(s); adj.push_back({}); alive.push_back(true); dsu.add();
        return i;
    }
    bool addEdge(const string& a, const string& b) {
        if (a == b) return false;
        int u = addProtein(a), v = addProtein(b);
        if (!adj[u].insert(v).second) return false;
        adj[v].insert(u); edges++; dsu.unite(u, v);
        return true;
    }
    bool removeEdge(const string& a, const string& b) {
        int u = get(a), v = get(b);
        if (u < 0 || v < 0 || !adj[u].erase(v)) return false;
        adj[v].erase(u); edges--; dirty = true;
        return true;
    }
    bool removeProtein(const string& s) {
        int u = get(s);
        if (u < 0) return false;
        for (int v : adj[u]) { adj[v].erase(u); edges--; }
        adj[u].clear(); alive[u] = false; id.erase(s); dirty = true;
        return true;
    }
    int root(int x) {
        if (dirty) {
            dsu = DSU();
            for (size_t i = 0; i < name.size(); i++) dsu.add();
            for (size_t u = 0; u < adj.size(); u++)
                for (int v : adj[u]) dsu.unite((int)u, v);
            dirty = false;
        }
        return dsu.find(x);
    }
    vector<int> shortestPath(int s, int t) {  // BFS
        vector<int> par(name.size(), -1), path;
        queue<int> q; q.push(s); par[s] = s;
        while (!q.empty() && par[t] < 0) {
            int u = q.front(); q.pop();
            for (int v : adj[u]) if (par[v] < 0) { par[v] = u; q.push(v); }
        }
        if (par[t] < 0) return path;
        for (int x = t; x != s; x = par[x]) path.push_back(x);
        path.push_back(s); reverse(path.begin(), path.end());
        return path;
    }
} net;

HWND win, boxA, boxB, boxK, out;
vector<pair<int, int>> highlight;  // edges drawn in red
const RECT canvas = {480, 10, 1070, 640};

void show(const string& s) { SetWindowTextA(out, s.c_str()); }

// trim, remove quotes, uppercase; returns "" if invalid
string clean(string s) {
    size_t a = s.find_first_not_of(" \t\r\n\""), b = s.find_last_not_of(" \t\r\n\"");
    if (a == string::npos) return "";
    s = s.substr(a, b - a + 1);
    if (s.size() > 30) return "";
    for (char& c : s) {
        if (!isalnum((unsigned char)c) && c != '-' && c != '_' && c != '.') return "";
        c = (char)toupper((unsigned char)c);
    }
    return s;
}
string text(HWND h) { char buf[64] = {0}; GetWindowTextA(h, buf, 64); return buf; }

void loadCSV() {
    char file[MAX_PATH] = "";
    OPENFILENAMEA o = {};
    o.lStructSize = sizeof(o); o.hwndOwner = win;
    o.lpstrFilter = "CSV Files\0*.csv\0All Files\0*.*\0";
    o.lpstrFile = file; o.nMaxFile = MAX_PATH;
    o.Flags = OFN_FILEMUSTEXIST | OFN_NOCHANGEDIR;
    if (!GetOpenFileNameA(&o)) return;
    ifstream in(file);
    if (!in) { show("Error: file could not be opened."); return; }
    string line; int added = 0, skipped = 0; bool first = true;
    while (getline(in, line)) {
        if (first && line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
        stringstream ss(line); string x, y;
        getline(ss, x, ','); getline(ss, y, ',');
        string a = clean(x), b = clean(y);
        if (first) { first = false; if (a.rfind("PROTEIN", 0) == 0) continue; }  // header
        if (a.empty()) skipped++;
        else if (y.find_first_not_of(" \r\t") == string::npos) net.addProtein(a);
        else if (!b.empty() && net.addEdge(a, b)) added++;
        else skipped++;
    }
    show("CSV loaded.\r\nInteractions added: " + to_string(added) +
         "\r\nLines skipped (invalid/duplicate): " + to_string(skipped));
}

void components() {
    unordered_map<int, vector<int>> groups;
    for (size_t i = 0; i < net.name.size(); i++)
        if (net.alive[i]) groups[net.root((int)i)].push_back((int)i);
    string s = "Connected components: " + to_string(groups.size()) + "\r\n";
    int n = 1;
    for (auto& g : groups) {
        if (n > 100) { s += "...\r\n"; break; }
        s += "\r\n" + to_string(n++) + ") size " + to_string(g.second.size()) + ": ";
        for (size_t i = 0; i < g.second.size() && i < 50; i++) s += net.name[g.second[i]] + " ";
        if (g.second.size() > 50) s += "...";
    }
    show(s);
}

void topK() {
    int k = atoi(text(boxK).c_str());
    if (k <= 0) { show("Error: k must be a positive number."); return; }
    priority_queue<pair<int, int>> heap;  // max-heap of (degree, id)
    for (size_t i = 0; i < net.name.size(); i++)
        if (net.alive[i]) heap.push({(int)net.adj[i].size(), (int)i});
    string s = "Top proteins by interactions:\r\n";
    for (int r = 1; r <= k && !heap.empty(); r++, heap.pop())
        s += to_string(r) + ". " + net.name[heap.top().second] + "  (" + to_string(heap.top().first) + ")\r\n";
    show(s);
}

void stats() {
    double v = (double)net.id.size(), e = (double)net.edges;
    double d = v > 1 ? 2 * e / (v * (v - 1)) : 0;
    show("Proteins: " + to_string(net.id.size()) + "\r\nInteractions: " + to_string(net.edges) +
         "\r\nNetwork density: " + to_string(d));
}

// Full graph: BFS from every protein
void allPaths() {
    vector<int> ids;
    for (size_t i = 0; i < net.name.size(); i++) if (net.alive[i]) ids.push_back((int)i);
    if (ids.empty()) { show("Error: load a CSV file or add proteins first."); return; }
    // pick any two connected proteins (preferably not direct neighbours)
    vector<pair<int, int>> apart, direct;
    for (int u : ids)
        for (int v : ids) {
            if (u >= v || net.root(u) != net.root(v)) continue;
            if (net.adj[u].count(v)) direct.push_back({u, v});
            else apart.push_back({u, v});
        }
    vector<pair<int, int>>& choices = apart.empty() ? direct : apart;
    if (choices.empty()) { show("No interactions in the network."); return; }
    static unsigned seed = GetTickCount();
    seed = seed * 1103515245u + 12345u;
    pair<int, int> pick = choices[(seed >> 16) % choices.size()];
    vector<int> p = net.shortestPath(pick.first, pick.second);
    SetWindowTextA(boxA, net.name[pick.first].c_str());
    SetWindowTextA(boxB, net.name[pick.second].c_str());
    string s = "Shortest path (" + to_string(p.size() - 1) + " steps):\r\n\r\n";
    for (size_t x = 0; x < p.size(); x++) s += (x ? " -> " : "") + net.name[p[x]];
    for (size_t x = 1; x < p.size(); x++) highlight.push_back({p[x - 1], p[x]});
    show(s);
}

void action(int cmd) {
    highlight.clear();
    static bool autoFilled = false;
    if (SendMessageA(boxA, EM_GETMODIFY, 0, 0) || SendMessageA(boxB, EM_GETMODIFY, 0, 0)) autoFilled = false;
    if (cmd == 5) loadCSV();
    else if (cmd == 8) components();
    else if (cmd == 9) topK();
    else if (cmd == 10) stats();
    else if (cmd == 6 && (autoFilled || (text(boxA).empty() && text(boxB).empty()))) { allPaths(); autoFilled = true; }
    else {
        string a = clean(text(boxA)), b = clean(text(boxB));
        bool two = cmd == 2 || cmd == 4 || cmd == 6 || cmd == 7;
        if (a.empty() || (two && b.empty()))
            show("Error: enter valid protein name(s).\r\nAllowed: letters, digits, - _ . (max 30)");
        else if (cmd == 1) {
            if (net.get(a) >= 0) show(a + " already exists.");
            else { net.addProtein(a); show("Added protein " + a); }
        }
        else if (cmd == 2) show(net.addEdge(a, b) ? "Added " + a + " - " + b : string("Error: duplicate or self-interaction."));
        else if (cmd == 3) show(net.removeProtein(a) ? "Removed " + a : string("Error: protein not found."));
        else if (cmd == 4) show(net.removeEdge(a, b) ? "Removed " + a + " - " + b : string("Error: interaction not found."));
        else {
            int u = net.get(a), v = net.get(b);
            if (u < 0 || v < 0) show("Error: protein not found.");
            else if (cmd == 7)
                show(a + " and " + b + (net.root(u) == net.root(v) ? " are" : " are NOT") + " in the same component.");
            else {
                vector<int> p = net.shortestPath(u, v);
                for (size_t i = 1; i < p.size(); i++) highlight.push_back({p[i - 1], p[i]});
                if (p.empty()) show("No path between " + a + " and " + b);
                else {
                    string s = "Shortest path (" + to_string(p.size() - 1) + " steps):\r\n";
                    for (size_t i = 0; i < p.size(); i++) s += (i ? " -> " : "") + net.name[p[i]];
                    show(s);
                }
            }
        }
    }
    InvalidateRect(win, NULL, TRUE);
}

void draw(HDC dc) {
    Rectangle(dc, canvas.left, canvas.top, canvas.right, canvas.bottom);
    SetBkMode(dc, TRANSPARENT);
    vector<int> ids;
    for (size_t i = 0; i < net.name.size(); i++) if (net.alive[i]) ids.push_back((int)i);
    if (ids.empty() || ids.size() > 60) {
        const char* m = ids.empty() ? "Network graph appears here" : "Graph drawing is shown for up to 60 proteins";
        TextOutA(dc, 620, 310, m, lstrlenA(m));
        return;
    }
    unordered_map<int, POINT> pos;
    for (size_t i = 0; i < ids.size(); i++) {
        double t = 2 * 3.14159265 * i / ids.size();
        pos[ids[i]] = {(LONG)(775 + 250 * cos(t)), (LONG)(325 + 270 * sin(t))};
    }
    HPEN gray = CreatePen(PS_SOLID, 1, RGB(150, 150, 150)), red = CreatePen(PS_SOLID, 4, RGB(220, 30, 30));
    HGDIOBJ oldPen = SelectObject(dc, gray);
    auto line = [&](int u, int v) { MoveToEx(dc, pos[u].x, pos[u].y, NULL); LineTo(dc, pos[v].x, pos[v].y); };
    for (int u : ids) for (int v : net.adj[u]) if (u < v) line(u, v);
    SelectObject(dc, red);
    for (auto& e : highlight) line(e.first, e.second);
    SelectObject(dc, oldPen);
    COLORREF colors[] = {RGB(173, 216, 230), RGB(180, 238, 180), RGB(255, 218, 150),
                         RGB(230, 190, 255), RGB(255, 182, 193), RGB(255, 250, 150)};
    for (int u : ids) {
        HBRUSH br = CreateSolidBrush(colors[net.root(u) % 6]);
        HGDIOBJ old = SelectObject(dc, br);
        POINT p = pos[u];
        Ellipse(dc, p.x - 16, p.y - 16, p.x + 16, p.y + 16);
        SelectObject(dc, old); DeleteObject(br);
        TextOutA(dc, p.x - 14, p.y - 8, net.name[u].c_str(), (int)net.name[u].size());
    }
    DeleteObject(gray); DeleteObject(red);
}

HWND make(const char* cls, const char* txt, DWORD style, int x, int y, int w, int h, int id = 0) {
    HWND c = CreateWindowExA(0, cls, txt, WS_CHILD | WS_VISIBLE | style, x, y, w, h,
                             win, (HMENU)(INT_PTR)id, NULL, NULL);
    SendMessageA(c, WM_SETFONT, (WPARAM)GetStockObject(DEFAULT_GUI_FONT), TRUE);
    return c;
}

LRESULT CALLBACK proc(HWND h, UINT msg, WPARAM wp, LPARAM lp) {
    if (msg == WM_CREATE) {
        win = h;
        make("STATIC", "Protein A:", 0, 10, 14, 70, 20);
        boxA = make("EDIT", "", WS_BORDER, 85, 10, 140, 24);
        make("STATIC", "Protein B:", 0, 240, 14, 70, 20);
        boxB = make("EDIT", "", WS_BORDER, 315, 10, 140, 24);
        make("STATIC", "Top k:", 0, 10, 46, 70, 20);
        boxK = make("EDIT", "10", WS_BORDER | ES_NUMBER, 85, 42, 60, 24);
        const char* labels[] = {"Add Protein (A)", "Add Interaction (A-B)", "Remove Protein (A)",
            "Remove Interaction (A-B)", "Load CSV File", "Shortest Path (BFS)", "Same Component? (A,B)",
            "Connected Components", "Top-k Proteins", "Network Statistics"};
        for (int i = 0; i < 10; i++)
            make("BUTTON", labels[i], 0, 10 + (i % 2) * 230, 80 + (i / 2) * 38, 215, 32, i + 1);
        out = make("EDIT", "Welcome! Add proteins or load a CSV file.",
                   WS_BORDER | WS_VSCROLL | ES_MULTILINE | ES_READONLY, 10, 280, 445, 360);
        return 0;
    }
    if (msg == WM_COMMAND && LOWORD(wp) >= 1 && LOWORD(wp) <= 10) { action(LOWORD(wp)); return 0; }
    if (msg == WM_PAINT) {
        PAINTSTRUCT ps; HDC dc = BeginPaint(h, &ps);
        SelectObject(dc, GetStockObject(DEFAULT_GUI_FONT));
        draw(dc); EndPaint(h, &ps);
        return 0;
    }
    if (msg == WM_DESTROY) { PostQuitMessage(0); return 0; }
    return DefWindowProcA(h, msg, wp, lp);
}

int WINAPI WinMain(HINSTANCE inst, HINSTANCE, LPSTR, int show_) {
    WNDCLASSA wc = {};
    wc.lpfnWndProc = proc; wc.hInstance = inst; wc.lpszClassName = "PPI";
    wc.hbrBackground = (HBRUSH)(COLOR_BTNFACE + 1);
    wc.hCursor = LoadCursorA(NULL, MAKEINTRESOURCEA(32512));
    RegisterClassA(&wc);
    DWORD style = WS_OVERLAPPED | WS_CAPTION | WS_SYSMENU | WS_MINIMIZEBOX;
    RECT r = {0, 0, 1080, 650};
    AdjustWindowRect(&r, style, FALSE);
    HWND h = CreateWindowExA(0, "PPI", "Protein-Protein Interaction Network Explorer", style,
        CW_USEDEFAULT, CW_USEDEFAULT, r.right - r.left, r.bottom - r.top, NULL, NULL, inst, NULL);
    ShowWindow(h, show_);
    MSG m;
    while (GetMessageA(&m, NULL, 0, 0) > 0) {
        if (!IsDialogMessageA(h, &m)) { TranslateMessage(&m); DispatchMessageA(&m); }
    }
    return 0;
}