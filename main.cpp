#include <bits/stdc++.h>
using namespace std;

struct term {
    int a, b, c, d;
    term(): a(0), b(0), c(0), d(0) {}
    term(int _a, int _b, int _c, int _d): a(_a), b(_b), c(_c), d(_d) {}
    bool operator==(const term& o) const { return b==o.b && c==o.c && d==o.d; }
    bool operator!=(const term& o) const { return !(*this==o); }
};

struct poly {
    int n;
    term *t;
    poly(): n(0), t(NULL) {}
    poly(int _n): n(_n) { t = _n? new term[_n]: NULL; }
    poly(const poly& p): n(p.n) {
        t = n? new term[n]: NULL;
        for (int i=0;i<n;++i) t[i]=p.t[i];
    }
    ~poly(){ if(t) delete [] t; }
    poly& operator=(const poly& o){
        if(this==&o) return *this;
        if(t) { delete [] t; t = NULL; }
        n = o.n;
        t = n? new term[n]: NULL;
        for (int i=0;i<n;++i) t[i]=o.t[i];
        return *this;
    }
    static bool cmp_term(const term& x, const term& y){
        if (x.b!=y.b) return x.b>y.b;
        if (x.c!=y.c) return x.c>y.c;
        if (x.d!=y.d) return x.d>y.d;
        return false;
    }
    void simplify(){
        if(n==0) return;
        sort(t, t+n, cmp_term);
        vector<term> v;
        v.reserve(n);
        for (int i=0;i<n;++i){
            if (t[i].a==0) continue;
            if (!v.empty() && !(t[i]!=v.back())){
                long long sum = (long long)v.back().a + t[i].a;
                v.back().a = (int)sum;
            } else {
                v.push_back(t[i]);
            }
        }
        vector<term> v2; v2.reserve(v.size());
        for (auto &x: v){ if (x.a!=0) v2.push_back(x); }
        if (t) { delete [] t; t=NULL; }
        n = (int)v2.size();
        if (n>0){ t = new term[n]; for (int i=0;i<n;++i) t[i]=v2[i]; }
    }
    poly operator+(const poly& o) const{
        poly ans(n + o.n);
        for (int i=0;i<n;++i) ans.t[i]=t[i];
        for (int i=0;i<o.n;++i) ans.t[n+i]=o.t[i];
        ans.simplify();
        return ans;
    }
    poly operator-(const poly& o) const{
        poly ans(n + o.n);
        for (int i=0;i<n;++i) ans.t[i]=t[i];
        for (int i=0;i<o.n;++i){ ans.t[n+i]=o.t[i]; ans.t[n+i].a *= -1; }
        ans.simplify();
        return ans;
    }
    poly operator*(const poly& o) const{
        if (n==0 || o.n==0) return poly();
        poly ans(n * o.n);
        int idx=0;
        for (int i=0;i<n;++i){
            for (int j=0;j<o.n;++j){
                long long ca = 1LL * t[i].a * o.t[j].a;
                ans.t[idx++] = term((int)ca, t[i].b + o.t[j].b, t[i].c + o.t[j].c, t[i].d + o.t[j].d);
            }
        }
        ans.simplify();
        return ans;
    }
    poly derivate() const{
        vector<term> v; v.reserve(n*3);
        for (int i=0;i<n;++i){
            const term &u = t[i];
            if (u.b>0){ v.emplace_back(u.a * u.b, u.b-1, u.c, u.d); }
            if (u.c>0){ v.emplace_back(u.a * u.c, u.b, u.c-1, u.d+1); }
            if (u.d>0){ v.emplace_back(-u.a * u.d, u.b, u.c+1, u.d-1); }
        }
        poly ans((int)v.size());
        for (int i=0;i<ans.n;++i) ans.t[i]=v[i];
        ans.simplify();
        return ans;
    }
    bool is_one() const{
        return n==1 && t[0].a==1 && t[0].b==0 && t[0].c==0 && t[0].d==0;
    }
    bool is_zero() const{ return n==0; }
    string to_string_poly() const{
        if (n==0) return string("0");
        string s;
        for (int i=0;i<n;++i){
            const term &u = t[i];
            int a = u.a;
            bool is_const = (u.b==0 && u.c==0 && u.d==0);
            if (i==0){
                if (is_const){ s += std::to_string(a); }
                else {
                    if (a==-1) s += "-";
                    else if (a!=1) s += std::to_string(a);
                    if (u.b>0){ s += 'x'; if (u.b>1){ s += '^'; s += std::to_string(u.b); } }
                    if (u.c>0){ s += "sin"; if (u.c>1){ s += '^'; s += std::to_string(u.c);} s += 'x'; }
                    if (u.d>0){ s += "cos"; if (u.d>1){ s += '^'; s += std::to_string(u.d);} s += 'x'; }
                }
            } else {
                if (a<0){ s += '-'; a = -a; }
                else s += '+';
                if (is_const){ s += std::to_string(a); }
                else {
                    if (a!=1) s += std::to_string(a);
                    if (u.b>0){ s += 'x'; if (u.b>1){ s += '^'; s += std::to_string(u.b); } }
                    if (u.c>0){ s += "sin"; if (u.c>1){ s += '^'; s += std::to_string(u.c);} s += 'x'; }
                    if (u.d>0){ s += "cos"; if (u.d>1){ s += '^'; s += std::to_string(u.d);} s += 'x'; }
                }
            }
        }
        return s;
    }
};

struct frac {
    poly p, q;
    frac() {}
    frac(int x){ p=poly(1); p.t[0]=term(x,0,0,0); q=poly(1); q.t[0]=term(1,0,0,0);} 
    frac(const term& _p){ p=poly(1); p.t[0]=_p; q=poly(1); q.t[0]=term(1,0,0,0);} 
    frac(const poly& _p, const poly& _q): p(_p), q(_q) {}
    static frac from_poly(const poly& r){ poly one(1); one.t[0]=term(1,0,0,0); return frac(r, one); }
    frac operator+(const frac& o) const{ return frac(p*o.q + q*o.p, q*o.q); }
    frac operator-(const frac& o) const{ return frac(p*o.q - q*o.p, q*o.q); }
    frac operator*(const frac& o) const{ return frac(p*o.p, q*o.q); }
    frac operator/(const frac& o) const{ return frac(p*o.q, q*o.p); }
    frac derivate() const{ poly pp = p.derivate(); poly qq = q.derivate(); return frac(pp*q - qq*p, q*q); }
    string to_string_frac() const{
        if (p.is_zero()) return string("0");
        if (q.is_one()) return p.to_string_poly();
        string s1 = p.to_string_poly();
        string s2 = q.to_string_poly();
        bool paren1 = (p.n > 1);
        bool paren2 = (q.n > 1);
        string out;
        if (paren1) out += '(';
        out += s1;
        if (paren1) out += ')';
        out += '/';
        if (paren2) out += '(';
        out += s2;
        if (paren2) out += ')';
        return out;
    }
};

struct Parser{
    const string &s; int n; int i;
    Parser(const string& _s): s(_s), n((int)_s.size()), i(0) {}

    bool end(){ return i>=n; }
    char peek(){ return i<n? s[i]: '\0'; }
    char get(){ return i<n? s[i++]: '\0'; }

    bool isop(char c){ return c=='+'||c=='-'||c=='*'||c=='/'||c==')'; }

    frac parse(){ return parseSum(); }

    frac parseSum(){
        frac lhs = parseProd();
        while (!end()){
            char c = peek();
            if (c=='+'){ get(); frac rhs = parseProd(); lhs = lhs + rhs; }
            else if (c=='-'){ get(); frac rhs = parseProd(); lhs = lhs - rhs; }
            else break;
        }
        return lhs;
    }

    frac parseProd(){
        frac lhs = parseFactor();
        while (!end()){
            char c = peek();
            if (c=='*'){ get(); frac rhs = parseFactor(); lhs = lhs * rhs; }
            else if (c=='/'){ get(); frac rhs = parseFactor(); lhs = lhs / rhs; }
            else break;
        }
        return lhs;
    }

    frac parseFactor(){
        if (!end() && (peek()=='+' || peek()=='-')){
            char sign = get();
            frac f = parseFactor();
            if (sign=='-'){
                poly neg = f.p;
                for (int k=0;k<neg.n;++k) neg.t[k].a *= -1;
                return frac(neg, f.q);
            } else return f;
        }
        if (!end() && peek()=='('){
            get();
            frac inside = parseSum();
            if (!end() && peek()==')') get();
            return inside;
        }
        return parseMonomial();
    }

    bool starts_with(int pos, const char* kw){
        for (int k=0; kw[k]; ++k){ if (pos+k>=n || s[pos+k]!=kw[k]) return false; }
        return true;
    }

    frac parseMonomial(){
        int a = 1, b=0,c=0,d=0;
        bool any=false;
        if (!end() && isdigit(peek())){
            long long v=0; while (!end() && isdigit(peek())){ v = v*10 + (get()-'0'); }
            a = (int)v; any=true;
        }
        while (!end()){
            if (isop(peek()) || peek()=='(') break;
            if (starts_with(i, "x")){
                get(); any=true; int k=1;
                if (!end() && peek()=='^'){
                    get(); long long v=0; bool has=false; while (!end() && isdigit(peek())){ v = v*10 + (get()-'0'); has=true; }
                    k = has? (int)v : 0;
                }
                b += k;
            } else if (starts_with(i, "sin")){
                i += 3; any=true; int k=1;
                if (!end() && peek()=='^'){
                    get(); long long v=0; bool has=false; while (!end() && isdigit(peek())){ v = v*10 + (get()-'0'); has=true; }
                    k = has? (int)v:0;
                }
                if (!end() && peek()=='x') get();
                c += k;
            } else if (starts_with(i, "cos")){
                i += 3; any=true; int k=1;
                if (!end() && peek()=='^'){
                    get(); long long v=0; bool has=false; while (!end() && isdigit(peek())){ v = v*10 + (get()-'0'); has=true; }
                    k = has? (int)v:0;
                }
                if (!end() && peek()=='x') get();
                d += k;
            } else if (isdigit(peek())){
                break;
            } else {
                break;
            }
        }
        if (!any){ a = 1; b=0;c=0;d=0; any=true; }
        poly num(1); num.t[0]=term(a,b,c,d); num.simplify();
        poly den(1); den.t[0]=term(1,0,0,0);
        return frac(num, den);
    }
};

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    string str; if(!(cin>>str)) return 0;
    Parser parser(str);
    frac f = parser.parse();
    string s_frac = f.to_string_frac();
    frac df = f.derivate();
    string s_der = df.to_string_frac();
    cout<<s_frac<<"\n"<<s_der<<"\n";
    return 0;
}
