#include <vector>
// #include <array>
#include <map>
#include <set>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
// #include <cctype>
// #include <cassert>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <random> 
#include <chrono> 





// =================== TP1 ===================

struct Sommet {
    double x=0.0, y=0.0, z=0.0;

    Sommet() = default;
    Sommet(double X,double Y,double Z) : x(X), y(Y), z(Z) {}
};

// ========= DES OPERATEURS ========== 
static inline Sommet operator+(const Sommet& a, const Sommet& b)
{
    return Sommet(a.x+b.x, a.y+b.y, a.z+b.z); 
}

static inline Sommet operator-(const Sommet& a, const Sommet& b)
{
    return Sommet(a.x-b.x, a.y-b.y, a.z-b.z);
}

static inline Sommet operator*(const Sommet& a, double s)
{
    return Sommet(a.x*s, a.y*s, a.z*s);
}

static inline Sommet operator/(const Sommet& a, double s)
{
    return Sommet(a.x/s, a.y/s, a.z/s);
}

static inline double dot(const Sommet& a, const Sommet& b)
{
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

static inline Sommet cross(const Sommet& a, const Sommet& b){
    return Sommet(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}

static inline double norm(const Sommet& a)
{
    return std::sqrt(dot(a,a));
}

struct Triangle {
    int s[3] = {-1,-1,-1};  
    int tv[3]= {-1,-1,-1};   // triangle voisin opposé

    Triangle() = default;
    Triangle(int a,int b,int c)
    { 
        s[0]=a;
        s[1]=b; 
        s[2]=c; 
    }
};

// cours
inline double orient2D(const Sommet& A, const Sommet& B, const Sommet& C){
    return (B.x - A.x)*(C.y - A.y) - (B.y - A.y)*(C.x - A.x);
}

// Test si P est dans le triangle (A,B,C)
// > 0  -> dedans
// = 0  -> sur un bord
// < 0  -> dehors
inline int inTriangle(const Sommet& A, const Sommet& B, const Sommet& C, const Sommet& P)
{
    double o1 = orient2D(A, B, P);
    double o2 = orient2D(B, C, P);
    double o3 = orient2D(C, A, P);

    const double eps = 1e-12; // tolérance numérique
    int s1 = (o1 > eps) ? +1 : (o1 < -eps ? -1 : 0);
    int s2 = (o2 > eps) ? +1 : (o2 < -eps ? -1 : 0);
    int s3 = (o3 > eps) ? +1 : (o3 < -eps ? -1 : 0);

    // Si tous les signes sont positifs ou tous négatifs -> intérieur
    if( (s1>=0 && s2>=0 && s3>=0) || (s1<=0 && s2<=0 && s3<=0) ){
        // au moins un =0 => sur le bord
        if(s1==0 || s2==0 || s3==0) return 0;
        return +1;
    }
    return -1;
}

// (note, insert)
inline bool onSegment2D(const Sommet& A, const Sommet& B, const Sommet& P, double eps=1e-12)
{
    // colinéarité
    double area2 = (B.x - A.x)*(P.y - A.y) - (B.y - A.y)*(P.x - A.x);
    if(std::fabs(area2) > eps) return false;

    double minx = std::min(A.x,B.x)-eps, maxx = std::max(A.x,B.x)+eps;
    double miny = std::min(A.y,B.y)-eps, maxy = std::max(A.y,B.y)+eps;

    return (P.x>=minx && P.x<=maxx && P.y>=miny && P.y<=maxy);
}

// inCircle2D VOIR NOTE COURS
inline double inCircle2D(const Sommet& A, const Sommet& B, const Sommet& C, const Sommet& D)
{
    double ax = A.x - D.x, ay = A.y - D.y;
    double bx = B.x - D.x, by = B.y - D.y;
    double cx = C.x - D.x, cy = C.y - D.y;

    double a2 = ax*ax + ay*ay;
    double b2 = bx*bx + by*by;
    double c2 = cx*cx + cy*cy;

    double det = ax*(by*c2 - b2*cy) - ay*(bx*c2 - b2*cx) + a2*(bx*cy - by*cx);
    return det;
}

struct Mesh {
    std::vector<Sommet>   TS;     // sommets
    std::vector<Triangle> TT;     // triangles
    std::vector<int>      VtoT;   // un triangle incident par sommet

    // on ajoute un sommet
    int addVertex(const Sommet& P){
        TS.push_back(P);
        VtoT.push_back(-1);
        return (int)TS.size()-1;
    }

    // on ajoute un triangle
    int addTriangle(int a,int b,int c){
        if(a<0||a>=(int)TS.size()||b<0||b>=(int)TS.size()||c<0||c>=(int)TS.size())
            throw std::runtime_error("addTriangle: index de sommet hors bornes");
        TT.emplace_back(a,b,c);
        int ti=(int)TT.size()-1;
        if(VtoT[a]==-1) VtoT[a]=ti;
        if(VtoT[b]==-1) VtoT[b]=ti;
        if(VtoT[c]==-1) VtoT[c]=ti;
        return ti;
    }

    // on va coudre les triangles (regarder note tablette CM1-2 et détails doc dans notes)
    void coudre(){
        std::map<std::pair<int,int>, std::pair<int,int>> edge2tri; // c'est une map d'arêtes à triangles
        for(auto& tr: TT) tr.tv[0]=tr.tv[1]=tr.tv[2]=-1; // triangle voisin opposé à s[i] (-1 si bord)

        for(int t=0;t<(int)TT.size();++t){ // pour chaque triangle

            for(int i=0;i<3;++i){ // pour chaque sommet

                int a = TT[t].s[(i+1)%3]; // sommet opposé
                int b = TT[t].s[(i+2)%3];

                auto key = std::minmax(a,b);
                auto it  = edge2tri.find(key); // on cherche l'arête

                if(it==edge2tri.end()){
                    edge2tri[key] = {t,i};        // stocke face t et index local i (sommet opposé)
                }else{
                    int u  = it->second.first;
                    int iu = it->second.second;
                    TT[t].tv[i]  = u;             // voisin détecté
                    TT[u].tv[iu] = t;
                }
            }
        }
    }



    // Pour sauvegarder OFF (regarder note pour OFF)
    bool saveOFF(const std::string& path) const {
        std::ofstream out(path);
        if(!out) return false;
        out << "OFF\n";
        out << TS.size() << " " << TT.size() << " 0\n";
        for(const auto& v: TS) out << v.x << " " << v.y << " " << v.z << "\n";
        for(const auto& f: TT) out << "3 " << f.s[0] << " " << f.s[1] << " " << f.s[2] << "\n";
        return true;
    }

    // JUSTE DES LOG POUR DEBUG
    // void report() const {
    //     int boundaryT = 0;
    //     for(const auto& tr: TT){
    //         if(tr.tv[0]<0 || tr.tv[1]<0 || tr.tv[2]<0) ++boundaryT;
    //     }
    //     std::set<std::pair<int,int>> edges;
    //     for(const auto& tr: TT){
    //         for(int i=0;i<3;++i){
    //             int a = tr.s[i];
    //             int b = tr.s[(i+1)%3];
    //             edges.insert(std::minmax(a,b));
    //         }
    //     }
    //     std::cout << "Mesh: |V|=" << TS.size()
    //               << " |F|=" << TT.size()
    //               << " |E|=" << edges.size()
    //               << "  boundaryTriangles=" << boundaryT << "\n";
    // }

    // TP2-3

    // Aire du triangle (a,b,c)
    double AireTriangle(int a,int b,int c) const {
        Sommet u = TS[b] - TS[a];
        Sommet v = TS[c] - TS[a];
        return 0.5 * norm(cross(u,v));
    }

    // Cotangente de l'angle AU SOMMET k dans (i,j,k)
    double cot(int i,int j,int k) const {
        Sommet u = TS[i] - TS[k];
        Sommet v = TS[j] - TS[k];
        double denom = norm(cross(u,v));
        return (denom>0.0)? dot(u,v)/denom : 0.0;
    }

    // Aire par sommet
    std::vector<double> AireSommet() const {
        std::vector<double> A(TS.size(), 0.0);
        for(const auto& tr : TT){
            double aire = AireTriangle(tr.s[0], tr.s[1], tr.s[2]);
            A[tr.s[0]] += aire/3.0;
            A[tr.s[1]] += aire/3.0;
            A[tr.s[2]] += aire/3.0;
        }
        return A;
    }

    // TODO
    // Liste d’adjacence cotangente : i -> [(j, w_ij)], en traitant chaque arête une seule fois via tv (VOIR NOTE !!!!!!!!!)
    std::vector<std::vector<std::pair<int,double>>> calculerAdjacenceCotangente() const {

        int n = (int)TS.size();

        std::vector<std::vector<std::pair<int,double>>> adj(n);

        // fonction pour ajouter poids w à l’arête a->b
        auto add_w = [&](int a,int b,double w){
            auto& L = adj[a];
            for(auto& p : L) if(p.first==b){ p.second += w; return; }
            L.push_back({b,w});
        };

        for(int t=0; t<(int)TT.size(); ++t){
            const auto& tr = TT[t];
            for(int e=0; e<3; ++e){
                int i = tr.s[(e+1)%3];
                int j = tr.s[(e+2)%3];
                int k = tr.s[e];                // sommet opposé dans t
                int tn = tr.tv[e];              // triangle voisin

                // traiter l'arête (i,j) une seule fois
                if(tn >= 0 && !(t < tn)) continue;

                double alpha = cot(i,j,k);
                double beta  = 0.0;

                if(tn >= 0){
                    const auto& trn = TT[tn];
                    int l = -1;
                    for(int q=0;q<3;++q){
                        int v = trn.s[q];
                        if(v!=i && v!=j){ l = v; break; }
                    }
                    beta = cot(i,j,l);
                }
                double w = 0.5 * (alpha + beta);

                add_w(i,j,w);
                add_w(j,i,w);
            }
        }
        return adj;
    }

    // TODO (note) https://en.wikipedia.org/wiki/Laplacian
    // Laplacien d'un scalaire 
    std::vector<double> laplacienScalaire(const std::vector<double>& u, const std::vector<std::vector<std::pair<int,double>>>& adj, const std::vector<double>& Ai) const {

        int n = (int)TS.size();

        std::vector<double> Lu(n, 0.0);
        
        for(int i=0;i<n;++i){
            double num = 0.0;
            for(auto [j,wij] : adj[i]) num += wij * (u[j] - u[i]);
            double denom = 2.0 * Ai[i];
            Lu[i] = (denom>0.0)? num / denom : 0.0;
        }
        return Lu;
    }

    // --- pas de temps explicite "sûr" 
    double pasDeTemps(const std::vector<std::vector<std::pair<int,double>>>& adj, const std::vector<double>& Ai) const {

        double dt = 1e9;
        
        for(size_t i=0;i<TS.size();++i){
            double sumw = 0.0;
            for(auto [j,wij] : adj[i]) sumw += std::max(0.0, wij);
            if(Ai[i] > 0.0 && sumw > 0.0)
                dt = std::min(dt, 0.25 * (Ai[i] / sumw)); // marge
        }

        if(dt==1e9) dt = 1e-3;
        return dt;
    }

    // TODO (bug faire log) FIXED
    // un pas de diffusion explicite avec Dirichlet (note)
    void pasDeDiffChaleur(std::vector<double>& u, double dt, const std::vector<int>& fixed_ids, const std::vector<double>& fixed_vals, const std::vector<std::vector<std::pair<int,double>>>& adj, const std::vector<double>& Ai) const
    {
        auto Lu = laplacienScalaire(u, adj, Ai);
        for(size_t i=0;i<u.size();++i) u[i] += dt * Lu[i];

        // Dirichlet
        for(size_t k=0;k<fixed_ids.size();++k){
            int i = fixed_ids[k];
            if(0 <= i && i < (int)u.size())
                u[i] = fixed_vals[k];
        }
    }

    // Courbure moyenne et normale
    void courbureEtNormales(std::vector<double>& H, std::vector<Sommet>& N, const std::vector<std::vector<std::pair<int,double>>>& adj, const std::vector<double>& Ai) const
    {
        const int n = (int)TS.size();
        H.assign(n, 0.0);
        N.assign(n, Sommet{0,0,1});

        std::vector<double> X(n), Y(n), Z(n);
        for(int i=0;i<n;++i){ X[i]=TS[i].x; Y[i]=TS[i].y; Z[i]=TS[i].z; }

        auto Dx = laplacienScalaire(X, adj, Ai);
        auto Dy = laplacienScalaire(Y, adj, Ai);
        auto Dz = laplacienScalaire(Z, adj, Ai);

        for(int i=0;i<n;++i){
            Sommet D{Dx[i], Dy[i], Dz[i]};
            double len = norm(D);
            H[i] = 0.5 * len;
            N[i] = (len>1e-12)? Sommet{-D.x/len, -D.y/len, -D.z/len} : Sommet{0,0,1};
        }
    }


    // Normales sommet de référence : somme des normales de faces (pondérées par aire), puis normalisation
    std::vector<Sommet> normalesSommets() const {
        std::vector<Sommet> Nref(TS.size(), Sommet{0,0,0});
        for (const auto& tr : TT) {
            const Sommet& a = TS[tr.s[0]];
            const Sommet& b = TS[tr.s[1]];
            const Sommet& c = TS[tr.s[2]];
            Sommet nT = cross(b - a, c - a); // = 2*aire * n_face
            Nref[tr.s[0]] = Nref[tr.s[0]] + nT;
            Nref[tr.s[1]] = Nref[tr.s[1]] + nT;
            Nref[tr.s[2]] = Nref[tr.s[2]] + nT;
        }

        for (auto& n : Nref) {
            double l = norm(n);
            if (l > 1e-12) n = n / l; else n = Sommet{0,0,1};
        }

        return Nref;
    }

    // Courbure moyenne SIGNÉE (note tp)
    void courbureSignee(std::vector<double>& Hs,
                            const std::vector<std::vector<std::pair<int,double>>>& adj,
                            const std::vector<double>& Ai) const
    {
        const int n = (int)TS.size();
        Hs.assign(n, 0.0);

        // champs coordonnées
        std::vector<double> X(n), Y(n), Z(n);
        for (int i=0;i<n;++i){ X[i]=TS[i].x; Y[i]=TS[i].y; Z[i]=TS[i].z; }

        // Laplaciens des coordonnées
        auto Dx = laplacienScalaire(X, adj, Ai);
        auto Dy = laplacienScalaire(Y, adj, Ai);
        auto Dz = laplacienScalaire(Z, adj, Ai);

        // normales de référence 
        auto Nref = normalesSommets();

        // projection signée
        for (int i=0;i<n;++i){
            double proj = Dx[i]*Nref[i].x + Dy[i]*Nref[i].y + Dz[i]*Nref[i].z; // D · n_ref
            Hs[i] = -0.5 * proj; // signe convexe/concave
        }
    }

    // TP4 TRIANGULATION

    // Triangle split
    int splitTriangle(int t, const Sommet& P){
        if(t < 0 || t >= (int)TT.size()) 
            throw std::runtime_error("splitTriangle: index de triangle invalide");

        // 1) ancien triangle
        int a = TT[t].s[0], b = TT[t].s[1], c = TT[t].s[2];

        // 2) nouveau sommet
        int m = addVertex(P);       

        // 3) remplace t par (a,b,m) puis ajoute (b,c,m) et (c,a,m)
        TT[t] = Triangle(a,b,m);   
        int t1 = addTriangle(b,c,m);
        int t2 = addTriangle(c,a,m);

        //t est
        if(VtoT[m] == -1) VtoT[m] = t;

        coudre();

        return m;
    }

    // trouve l'index local de l'arête (a,b) dans le triangle t (ordre indifférent), -1 si pas trouvée
    int edgeIndexInTri(int t, int a, int b) const 
    {
        if(t < 0 || t >= (int)TT.size())
        {
            return -1;
        } 
    
        const auto& tr = TT[t];

        for(int e=0 ; e<3; e++ )
        {
            int u = tr.s[(e+1)%3];
            int v = tr.s[(e+2)%3];

            if( (u==a && v==b) || (u==b && v==a) ) 
            {
                return e;
            }
        }

        return -1;
    }

    // Edge split
    int splitEdge(int t, int i, int j, const Sommet& P)
    {
        if(t < 0 || t >= (int)TT.size()) throw std::runtime_error("splitEdge: t invalide");

        int e = edgeIndexInTri(t, i, j);

        // if(e < 0) throw std::runtime_error("splitEdge: (i,j) n’est pas une arête de t");

        int a = TT[t].s[(e+1)%3];
        int b = TT[t].s[(e+2)%3];
        if(a!=i) std::swap(a,b); 
        int k  = TT[t].s[e]; 
        int tn = TT[t].tv[e]; 

        int m = addVertex(P);

        // côté t: (a,b,k) -> (a,m,k) + (m,b,k)
        TT[t] = Triangle(a, m, k);
        addTriangle(m, b, k);

        if(tn >= 0){
            // côté voisin: (b,a,l) -> (b,m,l) + (m,a,l)
            int l = -1; for(int q=0;q<3;++q){ int v=TT[tn].s[q]; if(v!=a && v!=b){ l=v; break; } }
            TT[tn] = Triangle(b, m, l);
            addTriangle(m, a, l);
        }

        coudre();    

        if(VtoT[m]==-1) VtoT[m]=t;

        return m;
    }

    // // Edge flip (note) parametre = triangle t et arête (i,j) de t
    void flipEdge(int t, int i, int j){
        if(t < 0 || t >= (int)TT.size())
            throw std::runtime_error("flipEdge: triangle invalide");

        int e = edgeIndexInTri(t, i, j);

        int tn = TT[t].tv[e];

        // Sommet opposé à l’arête dans chaque triangle
        int k = TT[t].s[e];
        int l = -1; 
        for(int q=0; q<3; ++q){
            int v = TT[tn].s[q];
            if(v != i && v != j){ l = v; break; }
        }

        TT[t]  = Triangle(k, i, l);
        TT[tn] = Triangle(k, l, j);

        coudre();
    }


    int insertPoint2D(const Sommet& P)
    {
        const double eps = 1e-12;

        // Chercher un triangle contenant P (ou P sur bord)
        for(int t=0; t<(int)TT.size(); ++t){
            const auto& tr = TT[t];
            const Sommet& A = TS[tr.s[0]];
            const Sommet& B = TS[tr.s[1]];
            const Sommet& C = TS[tr.s[2]];

            int where = inTriangle(A,B,C,P);
            if(where < 0) continue;

            if(where > 0){
                // P strictement à l'intérieur
                int m = splitTriangle(t, P);
                return m;
            }else{
                // P sur un bord: détecter l'arête
                int i0=-1, i1=-1;
                if(onSegment2D(A,B,P)) { i0 = tr.s[0]; i1 = tr.s[1]; }
                else if(onSegment2D(B,C,P)) { i0 = tr.s[1]; i1 = tr.s[2]; }
                else if(onSegment2D(C,A,P)) { i0 = tr.s[2]; i1 = tr.s[0]; }

                if(i0!=-1){
                    int m = splitEdge(t, i0, i1, P);
                    return m;
                }else{
                    // Rare: flottant -> fallback splitTriangle
                    int m = splitTriangle(t, P);
                    return m;
                }
            }
        }

        // Ici: P est DEHORS de l'enveloppe convexe actuelle.
        // on ajoute P comme sommet, puis on crée des triangles (i,j,P) pour chaque arête visible.

        coudre();

        // 1.a) Collecter les arêtes de BORD visibles sans modifier TT pendant le parcours
        std::vector<std::pair<int,int>> visibles;
        std::set<std::pair<int,int>> dedup;
        const int Tn = (int)TT.size();

        for(int t=0; t<Tn; ++t){
            const Triangle tr = TT[t]; // COPIE : safe si TT réalloue plus tard
            for(int e=0; e<3; ++e){
                if(tr.tv[e] >= 0) continue; // pas une arête de bord

                int i = tr.s[(e+1)%3];
                int j = tr.s[(e+2)%3];
                int k = tr.s[e];

                const Sommet& Vi = TS[i];
                const Sommet& Vj = TS[j];
                const Sommet& Vk = TS[k];

                double sP = orient2D(Vi, Vj, P);
                double sK = orient2D(Vi, Vj, Vk);

                if(std::fabs(sP) < eps || std::fabs(sK) < eps) continue;

                // VISIBILITÉ : P et k sont de côtés opposés de la droite (i->j)
                if(sP * sK < 0.0){
                    auto eord = std::minmax(i,j);
                    if(dedup.insert(eord).second){
                        visibles.push_back(eord);
                    }
                }
            }
        }

        // Ajouter le nouveau sommet P
        int m = addVertex(P);

        // Créer les triangles (i,j,m)
        for(auto [i,j] : visibles){
            const Sommet& Vi = TS[i];
            const Sommet& Vj = TS[j];

            // orient2D(Vi,Vj,P) > 0 => (i,j,m)
            if(orient2D(Vi, Vj, P) > 0.0)
                addTriangle(i, j, m);
            else
                addTriangle(j, i, m);
        }

        coudre();

        return m;
    }


    // true si le triangle t contient exactement les 3 indices (indépendamment de l'ordre)
    bool triHasVerts(int t, int a, int b, int c) const 
    {
        if(t < 0 || t >= (int)TT.size()) return false;

        int s0 = TT[t].s[0], s1 = TT[t].s[1], s2 = TT[t].s[2];
        int cnt = 0;
        cnt += (s0==a || s0==b || s0==c);
        cnt += (s1==a || s1==b || s1==c);
        cnt += (s2==a || s2==b || s2==c);

        return (cnt==3);
    }


    // Insertion "à la Lawson guidée" avec un sommet fictif F. (NOTE)
    // - F = (0,0,-100) est triangulé sur TOUTES les arêtes de bord (enveloppe extérieure).
    // - Si P est dehors: on split un triangle (F,a,b) visible, puis on propage par flips
    //   pour remplacer F par P sur toutes les arêtes de bord visibles.
    // Renvoie l'index du nouveau sommet inséré m (== P).
    int insertPoint2D_withFictiveAndFlips(const Sommet& P)
    {
        const double eps = 1e-12;

        // dedans / sur bord
        for(int t=0; t<(int)TT.size(); ++t){
            const auto& tr = TT[t];
            const Sommet &A=TS[tr.s[0]], &B=TS[tr.s[1]], &C=TS[tr.s[2]];
            int where = inTriangle(A,B,C,P);
            if(where < 0) continue;

            if(where > 0){
                return splitTriangle(t, P); // coudre() interne
            }else{
                int i0=-1, i1=-1;
                if(onSegment2D(A,B,P)) { i0=tr.s[0]; i1=tr.s[1]; }
                else if(onSegment2D(B,C,P)) { i0=tr.s[1]; i1=tr.s[2]; }
                else if(onSegment2D(C,A,P)) { i0=tr.s[2]; i1=tr.s[0]; }

                if(i0!=-1) return splitEdge(t, i0, i1, P);
                else       return splitTriangle(t, P);
            }
        }

        coudre();

        struct BEdge { int t,e,i,j,k; }; // triangle t, arête locale e=(i,j), k = sommet opposé (intérieur)
        std::vector<BEdge> bord;
        bord.reserve(TT.size()*2);

        const int Tn = (int)TT.size();
        for(int t=0; t<Tn; ++t)
        {
            const auto& tr = TT[t];
            for(int e=0; e<3; ++e)
            {
                if(tr.tv[e] >= 0) continue; // pas bord
                int i = tr.s[(e+1)%3];
                int j = tr.s[(e+2)%3];
                int k = tr.s[e];
                bord.push_back({t,e,i,j,k});
            }
        }

        //Déterminer quelles arêtes de bord sont VISIBLES depuis P.
        // Visibilité: orient2D(i,j,P) et orient2D(i,j,k) de signes opposés.
        std::set<std::pair<int,int>> edges_visibles;

        for(const auto& be : bord)
        {
            const Sommet& Vi = TS[be.i];
            const Sommet& Vj = TS[be.j];
            const Sommet& Vk = TS[be.k];
            double sP = orient2D(Vi, Vj, P);
            double sK = orient2D(Vi, Vj, Vk);

            if(std::fabs(sP) < eps || std::fabs(sK) < eps) continue;

            if(sP * sK < 0.0)
            {
                auto ord = std::minmax(be.i, be.j);
                edges_visibles.insert(ord);
            }
        }

        // Ajouter le sommet fictif F et trianguler TOUT le bord: triangles (F,i,j)
        int F = addVertex(Sommet{0.0, 0.0, -100.0});
        for(const auto& be : bord){
            const Sommet& Vi = TS[be.i];
            const Sommet& Vj = TS[be.j];
            if(orient2D(TS[F], Vi, Vj) > 0.0) addTriangle(F, be.i, be.j);
            else addTriangle(F, be.j, be.i);
        }
        coudre();

        // Choisir une arête visible (a,b) et splitter son triangle (F,a,b) pour insérer P
        // -> crée (F,P,a), (F,P,b), (P,a,b)
        int a=-1, b=-1;
        {
            auto it = edges_visibles.begin();
            a = it->first; b = it->second;
        }

        // retrouver le triangle (F,a,b)
        auto hasFab = [&](int t)->bool {
            return triHasVerts(t, F, a, b);
        };
        int tFab = -1;
        for(int t=0; t<(int)TT.size(); ++t){ if(hasFab(t)){ tFab = t; break; } }
        if(tFab < 0){
            // Si pas trouvé avec (a,b) dans cet ordre, c'est que l'ordre a/b a changé; mais triHasVerts ignore l'ordre.
            throw std::runtime_error("insertPoint2D_withFictiveAndFlips: triangle (F,a,b) introuvable.");
        }

        const int m = splitTriangle(tFab, P); // m = index du nouveau point P (ajouté)

        // Propagation par flips le long des AUTRES arêtes visibles.
        std::vector<int> stack;
        stack.push_back(a);
        stack.push_back(b);

        auto isVisible = [&](int u, int v)->bool{
            auto ord = std::minmax(u,v);
            return edges_visibles.find(ord) != edges_visibles.end();
        };

        while(!stack.empty()){
            int s = stack.back(); stack.pop_back();

            // trouver tp = triangle (F,P,s)
            int tp = -1;
            {
                for(int t=0; t<(int)TT.size(); ++t){
                    if(triHasVerts(t, F, m, s)){ tp = t; break; }
                }
            }
            if(tp < 0) continue; // pas de fan en (F,P,s) -> rien à faire

            // trouver tf = triangle (F,s,x) (x ≠ P), tel que l'arête (s,x) soit visible
            int tf = -1, x = -1;
            {
                for(int t=0; t<(int)TT.size(); ++t){
                    const auto& tr = TT[t];
                    bool hasF = (tr.s[0]==F || tr.s[1]==F || tr.s[2]==F);
                    bool hasS = (tr.s[0]==s || tr.s[1]==s || tr.s[2]==s);
                    if(!hasF || !hasS) continue;
                    // récupérer le 3ème sommet
                    int w=-1;
                    for(int q=0;q<3;++q){
                        int vq = tr.s[q];
                        if(vq!=F && vq!=s){ w=vq; break; }
                    }
                    if(w<0 || w==m) continue; // ignore (F,P,s) ou dégénérés
                    // l'arête candidate est (s,w) — faut qu'elle soit "visible"
                    if(isVisible(s, w)){ tf = t; x = w; break; }
                }
            }

            if(tf < 0) continue; // pas de triangle de bord visible adjacent -> stop côté s

            // On flip l'arête (F,s) entre tp et tf.
            // On peut appeler flipEdge avec le triangle tp et l'arête (F,s).
            try{
                flipEdge(tp, F, s);
                std::cout << "Flip (F," << s << ") dans triangles " << tp << " et " << tf << "\n";
            }catch(...){
                // en cas d'arête de bord (pas censé ici) ou autre souci, on abandonne cette direction
                continue;
            }

            // Après le flip, on a créé un nouveau triangle (F,P,x) -> on peut continuer à propager sur (F,x)
            stack.push_back(x);
        }
        
        removeVertexAndIncidentTriangles(F);

        reorientFacesCoherently();

        coudre();

        return m;
    }

    // Force l'orientation CCW du triangle
    inline void enforceCCW(Triangle& tr)
    {
        int a = tr.s[0], b = tr.s[1], c = tr.s[2];
    
        if(orient2D(TS[a], TS[b], TS[c]) <= 0.0) std::swap(tr.s[1], tr.s[2]);
    }

    void reorientFacesCoherently()
    {
        coudre();
        const int Tn = (int)TT.size();
        std::vector<char> seen(Tn, 0);
        std::vector<int>  Q; Q.reserve(Tn);

        for(int s=0; s<Tn; ++s){
            if(seen[s]) continue;
            seen[s]=1; Q.push_back(s);

            while(!Q.empty()){
                int t = Q.back(); Q.pop_back();
                for(int e=0; e<3; ++e){
                    int tn = TT[t].tv[e];
                    if(tn < 0) continue;
                    if(seen[tn]) continue;

                    // arête partagée (u,v)
                    int u = TT[t].s[(e+1)%3];
                    int v = TT[t].s[(e+2)%3];

                    // Dans tn, on veut que l’arête apparaisse en sens inverse (v,u).
                    int iu=-1, iv=-1;
                    for(int q=0;q<3;++q){
                        if(TT[tn].s[q]==u) iu=q;
                        if(TT[tn].s[q]==v) iv=q;
                    }
                    if(iu!=-1 && iv!=-1){
                        // Si dans tn l’ordre est (u, v), on swap pour obtenir (v, u)
                        int a=TT[tn].s[0], b=TT[tn].s[1], c=TT[tn].s[2];
                        // force CCW simple : si orient2D <=0, on swap
                        enforceCCW(TT[tn]);
                    }

                    seen[tn]=1;
                    Q.push_back(tn);
                }
            }
        }
    }



    // Supprime le sommet v et TOUS les triangles incidents à v (POUR FICTIF)
    // Re-indexe et recoud la topo
    void removeVertexAndIncidentTriangles(int v)
    {
        if(v < 0 || v >= (int)TS.size())
            throw std::runtime_error("removeVertexAndIncidentTriangles: index sommet invalide");

        //garder uniquement les triangles qui NE contiennent PAS v
        std::vector<Triangle> newTT;
        newTT.reserve(TT.size());
        for(const auto& tr : TT){
            if(tr.s[0]==v || tr.s[1]==v || tr.s[2]==v) continue; // on vire
            newTT.push_back(tr);
        }

        // construire un remapping des sommets (old -> new), en sautant v
        std::vector<int> remap(TS.size(), -1);
        std::vector<Sommet> newTS; newTS.reserve(TS.size()-1);
        int next = 0;
        for(int i=0; i<(int)TS.size(); ++i){
            if(i == v) continue;
            remap[i] = next++;
            newTS.push_back(TS[i]);
        }

        // remapper les indices des triangles
        for(auto& tr : newTT){
            for(int e=0; e<3; ++e){
                int ne = remap[tr.s[e]];
                if(ne < 0) {
                    throw std::runtime_error("removeVertexAndIncidentTriangles: remap invalide (triangle corrompu)");
                }
                tr.s[e] = ne;
            }
        }

        //remplacer TS/TT
        TS.swap(newTS);
        TT.swap(newTT);
        VtoT.assign(TS.size(), -1);
        for(int t=0; t<(int)TT.size(); ++t){
            for(int e=0; e<3; ++e){
                int s = TT[t].s[e];
                if(VtoT[s] == -1) VtoT[s] = t;
            }
        }

        // recoudre la connectivité (met à jour tv[])
        coudre();
    }

    // triangulation pts 2D, on prend pas le z en compte (note quand on monte en 3D)
    // Test si l’arête (i,j) du triangle t est localement Delaunay
    bool isEdgeLocallyDelaunay(int t, int i, int j, double eps = 1e-12) const {
        if(t < 0 || t >= (int)TT.size()) throw std::runtime_error("isEdgeLocallyDelaunay: t invalide");

        // vérifier que (i,j) est bien une arête de t et récupérer le voisin
        int e = -1;
        const auto& tr = TT[t];
        for(int q=0;q<3;++q){
            int u = tr.s[(q+1)%3], v = tr.s[(q+2)%3];
            if( (u==i && v==j) || (u==j && v==i) ){ e=q; break; }
        }
        // if(e < 0) throw std::runtime_error("isEdgeLocallyDelaunay: (i,j) n’est pas arête de t");

        int tn = tr.tv[e];
        if(tn < 0){
            // arête de bord: on ne peut pas tester avec un 2ème triangle — on la considère Delaunay localement
            return true;
        }

        // sommets opposés
        int k = tr.s[e]; // opposé dans t
        int l = -1;      // opposé dans tn
        for(int q=0;q<3;++q){ int v = TT[tn].s[q]; if(v != i && v != j){ l = v; break; } }

        const Sommet &A = TS[i], &B = TS[j], &K = TS[k], &L = TS[l];

        // Orienter ABC en CCW avant inCircle:
        // Test côté (i,j,k) : L ne doit pas être à l’intérieur du cercle de (i,j,k).
        double o1 = orient2D(A,B,K);
        double inc1 = (o1 >= 0) ? inCircle2D(A,B,K,L) : inCircle2D(B,A,K,L);

        // Test côté (j,i,l) : K ne doit pas être à l’intérieur du cercle de (j,i,l).
        double o2 = orient2D(B,A,L);
        double inc2 = (o2 >= 0) ? inCircle2D(B,A,L,K) : inCircle2D(A,B,L,K);

        // Localement Delaunay si « pas inside » des deux côtés (tolérance eps)
        return (inc1 <= eps) && (inc2 <= eps);
    }

    // Insertion d’un point en 2D + Lawson local autour du nouveau sommet.
    // Renvoie l’index du nouveau sommet
    int insertPointDelaunay2D(const Sommet& P, double eps = 1e-12){
        // insertion naïve (dans triangle ou sur arête) -> M coud.
        int m = insertPoint2D(P);

        // initialise la pile avec les arêtes OPPOSÉES à m
        //(pour chaque triangle incident à m, on pousse l'arête opposée)
        std::vector<std::pair<int,int>> stack;
        stack.reserve(16);

        auto pushOppEdgesOfM = [&](int tri){
            if(tri < 0 || tri >= (int)TT.size()) return;
            const auto& tr = TT[tri];
            for(int e=0; e<3; ++e){
                if(tr.s[e] == m){
                    // tv[e] est le voisin opposé à s[e], donc e est "l'arête opposée à m"
                    stack.emplace_back(tri, e);
                }
            }
        };

        // trouve tous les triangles incident à m (naïf mais simple)
        for(int t=0; t<(int)TT.size(); ++t){
            const auto& tr = TT[t];
            if(tr.s[0]==m || tr.s[1]==m || tr.s[2]==m) pushOppEdgesOfM(t);
        }

        //Lawson local : on légalise uniquement ces arêtes + propagation locale
        while(!stack.empty()){
            auto [t, e] = stack.back(); stack.pop_back();
            if(t < 0 || t >= (int)TT.size()) continue;
            if(e < 0 || e > 2) continue;

            // la topo a pu bouger : vérifier que l'opposé est encore m
            if(TT[t].s[e] != m) continue;

            int tn = TT[t].tv[e];
            if(tn < 0) continue; // bord -> rien à faire

            // arête à légaliser: (i,j) = arête opposée à s[e]==m
            int i = TT[t].s[(e+1)%3];
            int j = TT[t].s[(e+2)%3];

            // si pas localement Delaunay -> flip
            if(!isEdgeLocallyDelaunay(t, i, j, eps)){
                // flip recoud globalement
                flipEdge(t, i, j);

                // Après flip, les deux triangles concernés contiennent encore m.
                // On repousse leurs arêtes OPPOSÉES à m (propagation locale).
                if(t >= 0 && t < (int)TT.size()) pushOppEdgesOfM(t);

                // tn est toujours un index valide (même si sa géométrie a changé)
                if(tn >= 0 && tn < (int)TT.size()) pushOppEdgesOfM(tn);
            }
        }

        return m;
    }

    // Construction de la triangulation de Delaunay 2D par l'algorithme de Lawson. (eps pour inCircle)
    void makeDelaunay2D_Lawson(double eps = 1e-12){
        coudre();

        std::vector<std::pair<int,int>> stack;
        stack.reserve(3 * (int)TT.size());

        for(int t=0; t<(int)TT.size(); ++t){
            for(int e=0; e<3; ++e){
                int tn = TT[t].tv[e];
                if(tn >= 0 && t < tn) stack.emplace_back(t, e);
            }
        }

        // Taille initiale de la pile
        const size_t initial = stack.size();
        std::cout << "[lawson] pile initiale = " << initial << "\n";

        size_t step = 0; // nombre d'itérations traitées
        size_t flips = 0; // nombre de flips effectués
        const size_t logEvery = 5000; // log toutes les N itérations

        while(!stack.empty()){
            auto [t, e] = stack.back();
            stack.pop_back();
            ++step;

            // combien il reste dans la pile *après* avoir sorti l'élément courant
            if (step % logEvery == 0) {
                std::cout << "[lawson] step=" << step
                        << " | restants=" << stack.size()
                        << " | flips=" << flips << "\n";
            }

            if(t < 0 || t >= (int)TT.size()) continue;
            if(e < 0 || e > 2) continue;

            int tn = TT[t].tv[e];
            if(tn < 0) continue;

            int i = TT[t].s[(e+1)%3];
            int j = TT[t].s[(e+2)%3];

            if(!isEdgeLocallyDelaunay(t, i, j, eps)){
                flipEdge(t, i, j);
                ++flips;

                if(t >= 0 && t < (int)TT.size()){
                    for(int ee=0; ee<3; ++ee)
                        if(TT[t].tv[ee] >= 0) stack.emplace_back(t, ee);
                }
                if(tn >= 0 && tn < (int)TT.size()){
                    for(int ee=0; ee<3; ++ee)
                        if(TT[tn].tv[ee] >= 0) stack.emplace_back(tn, ee);
                }
            }
        }

        std::cout << "[lawson] fini. flips=" << flips
                << " | étapes=" << step << "\n";
    }

};

struct RGB { unsigned char r,g,b,a; };

// Pour la diffusion
RGB blueRed(double t01) {            // t01 in [0,1]
    t01 = std::min(1.0, std::max(0.0, t01));
    double r = t01;
    double g = 0.0;
    double b = 1.0 - t01;
    return RGB{(unsigned char)std::round(r*255),
               (unsigned char)std::round(g*255),
               (unsigned char)std::round(b*255),
               255};
}

// Palette divergente pour valeurs signées s ∈ [-1,1] : bleu (−), blanc (0), rouge (+)
RGB bwr(double s){
    s = std::max(-1.0, std::min(1.0, s));
    double r = (s > 0) ? 1.0            : (1.0 + s); // [-1,0]->[0,1], [0,1]->1
    double b = (s < 0) ? 1.0            : (1.0 - s);
    double g = 1.0 - std::abs(s);                    // blanc au centre
    return RGB{
        (unsigned char)std::round(r*255.0),
        (unsigned char)std::round(g*255.0),
        (unsigned char)std::round(b*255.0),
        255
    };
}

static inline RGB hsv2rgb(double h, double s, double v)
{
    double H = (h - std::floor(h)) * 6.0; // cycle
    double c = v * s;
    double x = c * (1 - std::fabs(std::fmod(H,2.0) - 1));
    double m = v - c;
    double r=0,g=0,b=0;
    int Hi = (int)std::floor(H);
    switch(Hi){
        case 0: r=c; g=x; b=0; break;
        case 1: r=x; g=c; b=0; break;
        case 2: r=0; g=c; b=x; break;
        case 3: r=0; g=x; b=c; break;
        case 4: r=x; g=0; b=c; break;
        default:r=c; g=0; b=x; break;
    }
    RGB out;
    out.r = (unsigned char)std::round((r+m)*255.0);
    out.g = (unsigned char)std::round((g+m)*255.0);
    out.b = (unsigned char)std::round((b+m)*255.0);
    out.a = 255;
    return out;
}

// Palette HSV : mappe s ∈ [-1,1] vers [0,1] puis HSV
RGB hsvPalette(double s){
    // normalise s de [-1,1] à [0,1]
    double h = (s + 1.0) * 0.5; 
    return hsv2rgb(h, 1.0, 1.0);
}

RGB rainbow(double t){
    t = (t < 0.0) ? 0.0 : ((t > 1.0) ? 1.0 : t);
    double r=0,g=0,b=0;

    if(t < 0.33){          // bleu -> vert
        double u = t / 0.33;
        r = 0; g = u; b = 1-u;
    }
    else if(t < 0.66){     // vert -> jaune
        double u = (t-0.33)/0.33;
        r = u; g = 1; b = 0;
    }
    else{                  // jaune -> rouge
        double u = (t-0.66)/0.34;
        r = 1; g = 1-u; b = 0;
    }

    return RGB{
        (unsigned char)std::round(r*255),
        (unsigned char)std::round(g*255),
        (unsigned char)std::round(b*255),
        255
    };
}

// Sauvegarder en COFF
bool saveCOFF(const std::string& path,
              const Mesh& M,
              const std::vector<RGB>& colors)
{
    std::ofstream out(path);
    if(!out) return false;
    out << "COFF\n";
    out << M.TS.size() << " " << M.TT.size() << " 0\n";
    for(size_t i=0;i<M.TS.size();++i){
        const auto& v = M.TS[i];
        const auto& c = colors[i];
        out << v.x << " " << v.y << " " << v.z << " "
            << (int)c.r << " " << (int)c.g << " " << (int)c.b << " " << (int)c.a << "\n";
    }
    for(const auto& f: M.TT)
        out << "3 " << f.s[0] << " " << f.s[1] << " " << f.s[2] << "\n";
    return true;
}

// Je fais pas de gestion d'erreur dans cette version (on par du principe que le fichier est bon)
bool loadOFF(const std::string& path, Mesh& M)
{
    std::ifstream in(path);
    if(!in) return false;

    std::string header;
    in >> header;
    if(header != "OFF" && header != "COFF") return false;

    int nV=0, nF=0, nE=0;
    in >> nV >> nF >> nE;

    M.TS.clear(); M.VtoT.clear(); M.TT.clear();
    M.TS.reserve(nV);
    M.VtoT.reserve(nV);
    M.TT.reserve(nF);

    // Sommets
    for(int i=0; i<nV; ++i){
        double x, y, z;
        in >> x >> y >> z;
        M.addVertex({x,y,z});
    }

    // Faces (k a b c)
    for(int f=0; f<nF; ++f){
        int k, a, b, c;
        in >> k >> a >> b >> c;   
        M.addTriangle(a,b,c);
    }

    M.coudre();
    return true;
}

// pour load les pts des terrains
bool loadTXT_pointsOnly(const std::string& path, std::vector<Sommet>& pts){
    std::ifstream in(path);
    if(!in) return false;
    int N; in >> N;
    if(!in || N<=2) return false;
    pts.clear(); pts.reserve(N);
    for(int i=0;i<N;++i){
        double x,y,z; in >> x >> y >> z;
        pts.push_back({x,y,z});
    }
    return true;
}

// LISTE DES MAINS DE TESTS (dans l'ordre de l'ennoncé de tp split,flip,...) c'est moche mais c'étais pour bien séparer et que j'ai juste a décommenter celle que je veux tester

// Main pour tester le split de triangle au barycentre (j'ai mis barycentre pour faire jolie pour le rendu sur le rapport)
// int main(int argc, char** argv){
//     if(argc < 2){
//         std::cerr << "Usage: " << argv[0] << " <mesh.off>\n";
//         return 1;
//     }

//     const std::string inPath = argv[1];

//     Mesh M;
//     if(!loadOFF(inPath, M)){
//         std::cerr << "Erreur: impossible de lire '" << inPath << "'.\n";
//         return 2;
//     }

//     if(M.TT.empty()){
//         std::cerr << "Erreur: aucun triangle dans le maillage.\n";
//         return 3;
//     }

//     // --- On split le triangle 0 au barycentre ---
//     const int t = 0;
//     const Triangle& tr = M.TT[t];
//     const Sommet& A = M.TS[tr.s[0]];
//     const Sommet& B = M.TS[tr.s[1]];
//     const Sommet& C = M.TS[tr.s[2]];
//     Sommet P = (A + B + C) / 3.0;   // barycentre

//     int m = M.splitTriangle(t, P);

//     const std::string outPath = "after_split.off";
//     if(!M.saveOFF(outPath)){
//         std::cerr << "Erreur: écriture '" << outPath << "'\n";
//         return 4;
//     }

//     std::cout << "OK: split triangle " << t 
//               << " -> nouveau sommet #" << m 
//               << " au barycentre. Résultat écrit dans '" << outPath << "'.\n";
//     return 0;
// }


// Main pour tester le split d'arête au milieu
// int main(int argc, char** argv){
//     if(argc < 2){
//         std::cerr << "Usage: " << argv[0] << " <mesh.off>\n";
//         return 1;
//     }
//     Mesh M;
//     if(!loadOFF(argv[1], M)){
//         std::cerr << "Erreur: lecture '" << argv[1] << "'\n";
//         return 2;
//     }
//     if(M.TT.empty()){
//         std::cerr << "Erreur: aucun triangle.\n";
//         return 3;
//     }

//     int t = 0;
//     int i = M.TT[t].s[0], j = M.TT[t].s[1];
//     Sommet Pi = M.TS[i], Pj = M.TS[j];
//     Sommet P{ (Pi.x+Pj.x)*0.5, (Pi.y+Pj.y)*0.5, (Pi.z+Pj.z)*0.5 }; // milieu

//     int m = M.splitEdge(t, i, j, P);

//     if(!M.saveOFF("after_edge_split.off")){
//         std::cerr << "Erreur: écriture 'after_edge_split.off'\n";
//         return 4;
//     }
//     std::cout << "OK: edge split sur {"<<i<<","<<j<<"} (tri "<<t<<") -> sommet #"<<m
//               << ". Résultat: after_edge_split.off\n";
//     return 0;
// }


// Main pour tester le flip d'arête
// int main(int argc, char** argv){
//     if(argc < 2){
//         std::cerr << "Usage: " << argv[0] << " <mesh.off>\n";
//         return 1;
//     }

//     Mesh M;
//     if(!loadOFF(argv[1], M)){
//         std::cerr << "Erreur: lecture '" << argv[1] << "'\n";
//         return 2;
//     }
//     if(M.TT.empty()){
//         std::cerr << "Erreur: aucun triangle.\n";
//         return 3;
//     }

//     // On tente un flip sur l’arête (s0,s1) du triangle 0
//     int t = 3;
//     int i = M.TT[t].s[0], j = M.TT[t].s[1];

//     try{
//         M.flipEdge(t, i, j);
//     }catch(const std::exception& e){
//         std::cerr << "Flip impossible: " << e.what() << "\n";
//         return 4;
//     }

//     if(!M.saveOFF("after_edge_flip.off")){
//         std::cerr << "Erreur: écriture 'after_edge_flip.off'\n";
//         return 5;
//     }

//     std::cout << "OK: edge flip sur {"<<i<<","<<j<<"} (tri "<<t<<"). "
//               << "Résultat: after_edge_flip.off\n";
//     return 0;
// }


// Main pour tester orient2D et son signe (plus oriente2D_sign)
// int main(){
//     Sommet A{0,0,0}, B{1,0,0}, C{0,1,0};   // CCW attendu
//     Sommet D{1,1,0};                       // CW pour (A,D,B)

//     std::cout << "orient2D(A,B,C) = " << orient2D(A,B,C)
//               << " -> sign=" << orient2D_sign(A,B,C) << " (CCW=+1)\n";

//     std::cout << "orient2D(A,D,B) = " << orient2D(A,D,B)
//               << " -> sign=" << orient2D_sign(A,D,B) << " (CW=-1)\n";

//     Sommet E{2,0,0}; // A,B,E alignés
//     std::cout << "orient2D(A,B,E) = " << orient2D(A,B,E)
//               << " -> sign=" << orient2D_sign(A,B,E) << " (0 si alignés)\n";
//     return 0;
// }


// Main pour tester inTriangle (dedans/dehors/sur bord)
// int main(){
//     Sommet A{0,0,0}, B{2,0,0}, C{0,2,0};

//     Sommet P1{0.5,0.5,0};   // dedans
//     Sommet P2{2,2,0};       // dehors
//     Sommet P3{1,0,0};       // sur le bord (AB)

//     std::cout << "P1: " << inTriangle(A,B,C,P1) << " (1=inside)\n";
//     std::cout << "P2: " << inTriangle(A,B,C,P2) << " (-1=outside)\n";
//     std::cout << "P3: " << inTriangle(A,B,C,P3) << " (0=on edge)\n";

//     return 0;
// }

// NOTE A SOIT MEME : PENSER faire le point fictif pour les insertions en dehors de l'enveloppe convexe, conecter a tout les sommets de l'enveloppe convexe au point fictif, ensuite le pts p si en dehors alors deja on split le triangle ou il est possiblement (jsp elastic) connecter, ensuite on regarde avec un while les triangles qui sont visible par (triangle plutot aretes) le pts p et on fait des flip (voir photo) des triangles fictif (infini) comme ça ils flip sur le vrai pts et se connecte avec le truc visible)

// Main pour tester l'insertion de point en 2D naif
// int main(int argc, char** argv){
//     if(argc < 2){
//         std::cerr << "Usage: " << argv[0] << " <mesh2D.off>\n";
//         return 1;
//     }
//      Mesh M;
//     if(!loadOFF(argv[1], M)){
//         std::cerr << "Erreur: lecture '" << argv[1] << "'\n";
//         return 2;
//     }
//     if(M.TT.empty()){
//         std::cerr << "Erreur: aucun triangle.\n";
//         return 3;
//     }

//     // Point test: barycentre du triangle 0 (assuré intérieur)
//     const Triangle& tr = M.TT[0];
//     Sommet A = M.TS[tr.s[0]];
//     Sommet B = M.TS[tr.s[1]];
//     Sommet C = M.TS[tr.s[2]];
//     // Sommet P{ (A.x+B.x+C.x)/3.0, (A.y+B.y+C.y)/3.0, 0.0 };

//     Sommet P{3.0, 3.0, 0.0};

//     try{
//         // int m = M.insertPoint2D(P);
//         int m = M.insertPoint2D_withFictiveAndFlips(P);
//         std::cout << "Insertion OK, nouveau sommet #" << m << "\n";
//     }catch(const std::exception& e){
//         std::cerr << "Insertion échouée: " << e.what() << "\n";
//         return 4;
//     }

//     if(!M.saveOFF("after_insert.off")){
//         std::cerr << "Erreur: écriture 'after_insert.off'\n";
//         return 5;
//     }
//     std::cout << "Résultat écrit: after_insert.off\n";
//     return 0;
// }


// Main pour tester si une arête est localement Delaunay
// int main(int argc, char** argv){
//     if(argc < 2){
//         std::cerr << "Usage: " << argv[0] << " <triangulation2D.off>\n";
//         return 1;
//     }
//     Mesh M;
//     if(!loadOFF(argv[1], M)){ std::cerr << "Lecture impossible\n"; return 2; }
//     if(M.TT.empty()){ std::cerr << "Aucun triangle\n"; return 3; }

//     // Choisir l’arête (s0,s1) du triangle 0 si elle est interne
//     int t = 0;
//     int i = M.TT[t].s[0], j = M.TT[t].s[1];
//     int e = -1; for(int q=0;q<3;++q){ int u=M.TT[t].s[(q+1)%3], v=M.TT[t].s[(q+2)%3]; if((u==i&&v==j)||(u==j&&v==i)) e=q; }
//     if(e<0){ std::cerr << "Pas une arête du tri 0\n"; return 4; }
//     if(M.TT[t].tv[e] < 0){ std::cout << "Arête de bord, on la considère Delaunay.\n"; return 0; }

//     bool delaunay = M.isEdgeLocallyDelaunay(t,i,j);
//     std::cout << "Edge {"<<i<<","<<j<<"} localement Delaunay ? " << (delaunay ? "oui" : "non") << "\n";

//     if(!delaunay){
//         try{
//             M.flipEdge(t,i,j);
//             std::cout << "Flip effectué. Sauvegarde after_flip.off\n";
//             M.saveOFF("after_flip.off");
//         }catch(const std::exception& e){
//             std::cerr << "Flip impossible: " << e.what() << "\n";
//         }
//     }
//     return 0;
// }

// NOTE : verifier si toute le .off est delaunay (dire le nombre de delaunay et le nombre de non delaunay)
// Main pour tester si tout le maillage est localement Delaunay
// int main(int argc, char** argv){
//     if(argc < 2){
//         std::cerr << "Usage: " << argv[0] << " <triangulation2D.off>\n";
//         return 1;
//     }
//     Mesh M;
//     if(!loadOFF(argv[1], M)){ std::cerr << "Lecture impossible\n"; return 2; }
//     if(M.TT.empty()){ std::cerr << "Aucun triangle\n"; return 3; }

//     int delaunayCount = 0;
//     int nonDelaunayCount = 0;
//     for(int t=0; t<(int)M.TT.size(); ++t){
//         const auto& tr = M.TT[t];
//         for(int e=0; e<3; ++e){
//             int i = tr.s[(e+1)%3];
//             int j = tr.s[(e+2)%3];
//             if(!M.isEdgeLocallyDelaunay(t, i, j)){
//                 nonDelaunayCount++;
//                 std::cout << "Arête non Delaunay trouvée entre sommets {" << i << "," << j << "} dans le triangle " << t << "\n";
//             }
//             else{
//                 delaunayCount++;
//             }
//         }
//     }

//     if(nonDelaunayCount == 0){
//         std::cout << "La triangulation est entièrement Delaunay.\n";
//     } else {
//         std::cout << "Total d'arêtes non Delaunay: " << nonDelaunayCount << "\n";
//         std::cout << "Total d'arêtes Delaunay: " << delaunayCount << "\n";
//     }

//     return 0;
// }


// Main pour rendre la triang. Delaunay via Lawson
// int main(int argc, char** argv){
//     if(argc < 2){
//         std::cerr << "Usage: " << argv[0] << " <triangulation2D.off>\n";
//         return 1;
//     }
//     Mesh M;
//     if(!loadOFF(argv[1], M)){
//         std::cerr << "Lecture impossible\n";
//         return 2;
//     }
//     if(M.TT.empty()){
//         std::cerr << "Aucun triangle\n";
//         return 3;
//     }

//     // Lawson: rend la triangulation Delaunay (2D, z=0)
//     M.makeDelaunay2D_Lawson();

//     if(!M.saveOFF("after_lawson.off")){
//         std::cerr << "Échec écriture 'after_lawson.off'\n";
//         return 4;
//     }
//     std::cout << "OK: triangulation rendue Delaunay. Fichier: after_lawson.off\n";
//     return 0;
// }

// Main pour tester l'insertion de point en 2D Delaunay
// int main(int argc, char** argv){
//     if(argc < 2){
//         std::cerr << "Usage: " << argv[0] << " <triangulation2D.off>\n";
//         return 1;
//     }
//     Mesh M;
//     if(!loadOFF(argv[1], M)){ std::cerr << "Lecture impossible\n"; return 2; }
//     if(M.TT.empty()){ std::cerr << "Aucun triangle\n"; return 3; }

//     // insère un point au milieu du triangle 0, avec Delaunay local
//     const Triangle& tr = M.TT[0];
//     Sommet A = M.TS[tr.s[0]], B = M.TS[tr.s[1]], C = M.TS[tr.s[2]];
//     // Sommet P{ (A.x+B.x+C.x)/3.0, (A.y+B.y+C.y)/3.0, 0.0 }; // dedans 
//     Sommet P{3.0, 3.0, 0.0}; // dehors celui la

//     int m = M.insertPointDelaunay2D(P);
//     std::cout << "Insertion Delaunay locale OK, nouveau sommet #" << m << "\n";

//     M.saveOFF("after_insert_delaunay.off");
//     std::cout << "Écrit: after_insert_delaunay.off\n";
//     return 0;
// }


// Main pour lire points 3D, trianguler Delaunay en 2D (XY), sauvegarder OFF
// int main(int argc, char** argv){
//     if(argc < 2){ std::cerr << "Usage: " << argv[0] << " terrain.txt\n"; return 1; }

//     std::vector<Sommet> P;
//     if(!loadTXT_pointsOnly(argv[1], P)){ std::cerr << "Lecture txt échouée\n"; return 2; }

//     Mesh M; M.TS.clear(); M.TT.clear(); M.VtoT.clear();

//     // Trouver 3 points non-colinéaires pour démarrer (peut pas sinon)
//     int i0=-1,i1=-1,i2=-1;
//     for(int a=0; a<(int)P.size() && i2<0; ++a)
//       for(int b=a+1; b<(int)P.size() && i2<0; ++b)
//         for(int c=b+1; c<(int)P.size(); ++c){
//             double s = (P[b].x-P[a].x)*(P[c].y-P[a].y) - (P[b].y-P[a].y)*(P[c].x-P[a].x);
//             if(std::fabs(s)>1e-12){ i0=a; i1=b; i2=c; break; }
//         }
//     if(i2<0){ std::cerr << "Points colinéaires\n"; return 3; }

//     std::cout << "Points initiaux: " << i0 << " " << i1 << " " << i2 << "\n";

//     // Les 3 premiers sommets
//     int v0 = M.addVertex(P[i0]);
//     int v1 = M.addVertex(P[i1]);
//     int v2 = M.addVertex(P[i2]);

//     if(orient2D(P[i0],P[i1],P[i2]) > 0) M.addTriangle(v0,v1,v2);
//     else                                 M.addTriangle(v0,v2,v1);
//     M.coudre();

//     // Insertion naïve (XY), Z conservé (shuffle eviter pire cas)
//     std::vector<int> order(P.size());
//     std::iota(order.begin(), order.end(), 0);
//     std::swap(order[0], order[i0]);
//     std::swap(order[1], order[i1]==0?i0:order[i1]);
//     std::swap(order[2], order[i2]==0?i0:(order[i2]==1?i1:order[i2]));
//     std::random_shuffle(order.begin()+3, order.end());

//     std::cout << "Ordre insertion: ";

//     for(int idx : order){
//         if(idx==i0 || idx==i1 || idx==i2) continue;
//         M.insertPoint2D(P[idx]); // ta version gère dedans/sur bord/dehors
//         std::cout << idx << " "; std::cout.flush();
//     }

//     // 6) Lawson
//     M.makeDelaunay2D_Lawson();

//     std::cout << "\nDelaunay OK. Triangles: " << M.TT.size() << "\n";

//     // 7) Nettoyage sinon face dans le mauvais sens (comme exemple rapport)
//     M.reorientFacesCoherently();
//     M.coudre();
//     if(!M.saveOFF("terrain_delaunay.off")){
//         std::cerr << "Échec écriture\n"; return 4;
//     }
//     std::cout << "OK -> terrain_delaunay.off\n";
//     return 0;
// }

// Main pour lire points 3D, trianguler naïvement en 2D (XY), sauvegarder OFF
int main(int argc, char** argv){
    if(argc < 2){
        std::cerr << "Usage: " << argv[0] << " terrain.txt [out.off]\n";
        return 1;
    }

    // DES UTILS TROUVER SUR FORUM MAIS PAS TESTER DIFF ENCORE AVEC OU SANS. (TODO !!!!!!!!!!!!)
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    std::vector<Sommet> P;
    if(!loadTXT_pointsOnly(argv[1], P)){
        std::cerr << "Lecture txt échouée\n";
        return 2;
    }
    // if(P.size() < 3){
    //     std::cerr << "Pas assez de points\n";
    //     return 3;
    // }

    Mesh M; 
    M.TS.clear(); M.TT.clear(); M.VtoT.clear();

    //Trouver 3 points non-colinéaires pour init
    int i0=-1,i1=-1,i2=-1;
    for(int a=0; a<(int)P.size() && i2<0; ++a)
      for(int b=a+1; b<(int)P.size() && i2<0; ++b)
        for(int c=b+1; c<(int)P.size(); ++c){
            double s = (P[b].x-P[a].x)*(P[c].y-P[a].y) - (P[b].y-P[a].y)*(P[c].x-P[a].x);
            if(std::fabs(s) > 1e-12){ i0=a; i1=b; i2=c; break; }
        }
    if(i2 < 0){
        std::cerr << "Tous les points sont (quasi) colinéaires\n";
        return 4;
    }

    //Ajouter le triangle initial (CCW en XY)
    int v0 = M.addVertex(P[i0]);
    int v1 = M.addVertex(P[i1]);
    int v2 = M.addVertex(P[i2]);
    if(orient2D(P[i0], P[i1], P[i2]) > 0.0) M.addTriangle(v0,v1,v2);
    else                                    M.addTriangle(v0,v2,v1);
    M.coudre();

    // Ordre d’insertion (shuffle pour éviter les pires cas)
    std::vector<int> order(P.size());
    std::iota(order.begin(), order.end(), 0);

    std::swap(order[0], order[i0]);
    // les deux suivants : on les met en [1] et [2] sans collision
    if (i1 == 0) i1 = i0;
    if (i2 == 0) i2 = i0;
    std::swap(order[1], order[i1]);
    std::swap(order[2], order[i2]);

    // shuffle à partir de 3
    std::mt19937 rng((unsigned)std::chrono::high_resolution_clock::now().time_since_epoch().count());
    std::shuffle(order.begin()+3, order.end(), rng);

    //Insertion naïve (PAS de Delaunay, PAS de flips après)
    const int totalToInsert = (int)P.size() - 3;
    const int logEvery = std::max(100, totalToInsert/20); // pas utile dans cette version (bien plus rapide qu'avec delaunay, delaunay environ une vingtaine de minutes a générer alpes_poissons)
    int done = 0;

    std::cout << "[naive] insertion de " << totalToInsert << " points...\n";
    for (int idx : order){
        if (idx==i0 || idx==i1 || idx==i2) continue;
        M.insertPoint2D(P[idx]);  // <-- ta version “sale” : dedans/sur-bord/dehors
        if ((++done % logEvery) == 0){
            std::cout << "  - " << done << "/" << totalToInsert 
                      << " | |V|=" << M.TS.size() 
                      << " |F|=" << M.TT.size() << "\n";
        }
    }
    std::cout << "[naive] terminé. |V|=" << M.TS.size() << " |F|=" << M.TT.size() << "\n";

    // au cas ou (ex)
    M.reorientFacesCoherently();
    M.coudre();

    std::string out = (argc >= 3) ? argv[2] : "terrain_naif.off";
    if(!M.saveOFF(out)){
        std::cerr << "Échec écriture '" << out << "'\n";
        return 5;
    }
    std::cout << "OK -> " << out << "\n";
    return 0;
}
