#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace std;

const double EPS = 1e-9;

struct Vector2D {
    double x, y;
    Vector2D(double x=0,double y=0):x(x),y(y){}
    Vector2D operator+(const Vector2D& o) const {return {x+o.x,y+o.y};}
    Vector2D operator-(const Vector2D& o) const {return {x-o.x,y-o.y};}
    Vector2D operator*(double s) const {return {x*s,y*s};}
    Vector2D operator-() const {return {-x, -y};}
    double Dot(const Vector2D& o) const {return x*o.x+y*o.y;}
    double Cross(const Vector2D& o) const {return x*o.y-y*o.x;}
    double Len() const {return sqrt(x*x+y*y);}
};

struct Polygon {
    vector<Vector2D> vertices;
    void MoveByVec(const Vector2D& v){
        for(auto& p:vertices)p=p+v;
    }
};

int n1,n2,m;
Polygon polygon1, polygon2;
vector<Vector2D> testCases;

//////////////////////////////////////////////////////////////
// BVH
//////////////////////////////////////////////////////////////

struct AABB{
    double minx,maxx,miny,maxy;
    bool Intersect(const AABB& o) const{
        return !(maxx<o.minx||minx>o.maxx||maxy<o.miny||miny>o.maxy);
    }
};

struct BVHNode{
    AABB box;
    int l=-1,r=-1;
    vector<int> ids;
};

vector<BVHNode> bvh;

AABB GetEdgeBox(int i){
    auto& v=polygon1.vertices;
    Vector2D a=v[i],b=v[(i+1)%v.size()];
    return {min(a.x,b.x),max(a.x,b.x),min(a.y,b.y),max(a.y,b.y)};
}

int BuildBVH(vector<int>& ids){
    BVHNode node;
    node.box={1e18,-1e18,1e18,-1e18};

    for(int id:ids){
        auto box=GetEdgeBox(id);
        node.box.minx=min(node.box.minx,box.minx);
        node.box.maxx=max(node.box.maxx,box.maxx);
        node.box.miny=min(node.box.miny,box.miny);
        node.box.maxy=max(node.box.maxy,box.maxy);
    }

    if(ids.size()<=8){
        node.ids=ids;
        bvh.push_back(node);
        return bvh.size()-1;
    }

    double dx=node.box.maxx-node.box.minx;
    double dy=node.box.maxy-node.box.miny;

    if(dx>dy)
        sort(ids.begin(),ids.end(),[](int a,int b){
            return polygon1.vertices[a].x<polygon1.vertices[b].x;
        });
    else
        sort(ids.begin(),ids.end(),[](int a,int b){
            return polygon1.vertices[a].y<polygon1.vertices[b].y;
        });

    int mid=ids.size()/2;
    vector<int> L(ids.begin(),ids.begin()+mid);
    vector<int> R(ids.begin()+mid,ids.end());

    int idx=bvh.size();
    bvh.push_back(node);

    bvh[idx].l=BuildBVH(L);
    bvh[idx].r=BuildBVH(R);

    return idx;
}

void QueryBVH(int u,const AABB& box,vector<int>& res){
    if(u==-1) return;
    if(!bvh[u].box.Intersect(box)) return;

    if(bvh[u].l==-1){
        for(int id:bvh[u].ids) res.push_back(id);
        return;
    }

    QueryBVH(bvh[u].l,box,res);
    QueryBVH(bvh[u].r,box,res);
}

//////////////////////////////////////////////////////////////
// Convex decomposition (triangle fan)
//////////////////////////////////////////////////////////////

vector<Polygon> Triangulate(const Polygon& poly){
    vector<Polygon> res;
    int n=poly.vertices.size();
    for(int i=1;i<n-1;i++){
        Polygon t;
        t.vertices={poly.vertices[0],poly.vertices[i],poly.vertices[i+1]};
        res.push_back(t);
    }
    return res;
}

//////////////////////////////////////////////////////////////
// GJK + EPA
//////////////////////////////////////////////////////////////

int SupportIndex(const vector<Vector2D>& v,const Vector2D& dir){
    int best=0;
    double bestDot=v[0].Dot(dir);
    for(int i=1;i<v.size();i++){
        double d=v[i].Dot(dir);
        if(d>bestDot){bestDot=d;best=i;}
    }
    return best;
}

Vector2D Support(const Polygon& A,const Polygon& B,const Vector2D& dir){
    int ia=SupportIndex(A.vertices,dir);
    int ib=SupportIndex(B.vertices,dir*-1);
    return A.vertices[ia]-B.vertices[ib];
}

bool GJK(const Polygon& A,const Polygon& B,vector<Vector2D>& simplex){
    Vector2D dir(1,0);
    simplex.clear();
    simplex.push_back(Support(A,B,dir));
    dir=simplex[0]*-1;

    for(int iter=0;iter<50;iter++){
        Vector2D p=Support(A,B,dir);
        if(p.Dot(dir)<0) return false;
        simplex.push_back(p);

        if(simplex.size()==2){
            Vector2D a=simplex[1],b=simplex[0];
            Vector2D ab=b-a;
            dir=Vector2D(-ab.y,ab.x);
            if(dir.Dot(-a)<0) dir=dir*-1;
        }else{
            Vector2D a=simplex[2],b=simplex[1],c=simplex[0];
            Vector2D ab=b-a,ac=c-a;

            Vector2D abp=Vector2D(-ab.y,ab.x);
            if(abp.Dot(c-a)>0) abp=abp*-1;
            if(abp.Dot(-a)>0){
                simplex.erase(simplex.begin());
                dir=abp; continue;
            }

            Vector2D acp=Vector2D(-ac.y,ac.x);
            if(acp.Dot(b-a)>0) acp=acp*-1;
            if(acp.Dot(-a)>0){
                simplex.erase(simplex.begin()+1);
                dir=acp; continue;
            }
            return true;
        }
    }
    return false;
}

Vector2D EPA(const Polygon& A,const Polygon& B,vector<Vector2D>& poly){
    for(int iter=0;iter<50;iter++){
        double bestDist=1e18;
        int idx=-1;
        Vector2D bestN;

        for(int i=0;i<poly.size();i++){
            Vector2D a=poly[i],b=poly[(i+1)%poly.size()];
            Vector2D e=b-a;
            Vector2D n=Vector2D(-e.y,e.x);
            double len=n.Len();
            if(len<EPS) continue;
            n=n*(1.0/len);

            if(n.Dot(a)<0) n=n*-1;
            double d=n.Dot(a);

            if(d<bestDist){
                bestDist=d; idx=i; bestN=n;
            }
        }

        Vector2D p=Support(A,B,bestN);
        double d=p.Dot(bestN);

        if(d-bestDist<EPS) return bestN*d;

        poly.insert(poly.begin()+idx+1,p);
    }
    return {0,0};
}

//////////////////////////////////////////////////////////////
// PreProcess
//////////////////////////////////////////////////////////////

void PreProcess(){
    vector<int> ids(n1);
    for(int i=0;i<n1;i++) ids[i]=i;
    BuildBVH(ids);
}

//////////////////////////////////////////////////////////////
// GenSolution
//////////////////////////////////////////////////////////////

Vector2D GenSolution(const Vector2D& vec)
{
    Polygon B=polygon2;
    B.MoveByVec(vec);

    // AABB
    AABB box={1e18,-1e18,1e18,-1e18};
    for(auto& v:B.vertices){
        box.minx=min(box.minx,v.x);
        box.maxx=max(box.maxx,v.x);
        box.miny=min(box.miny,v.y);
        box.maxy=max(box.maxy,v.y);
    }

    vector<int> ids;
    QueryBVH(0,box,ids);
    if(ids.empty()) return {0,0};

    Polygon local;
    for(int id:ids)
        local.vertices.push_back(polygon1.vertices[id]);

    if(local.vertices.size()<3) return {0,0};

    auto pieces=Triangulate(local);

    Vector2D best(0,0);
    double bestLen=1e18;

    for(auto& p:pieces){
        vector<Vector2D> simplex;
        if(GJK(p,B,simplex)){
            Vector2D mtv=EPA(p,B,simplex);
            double l=mtv.Len();
            if(l<bestLen){
                bestLen=l;
                best=mtv;
            }
        }
    }

    return best;
}

//////////////////////////////////////////////////////////////
// main 保持不变
//////////////////////////////////////////////////////////////

int main()
{
    cin >> n1 >> n2;

    polygon1.vertices.resize(n1);
    for (int i = 0; i < n1; ++i)
        cin >> polygon1.vertices[i].x >> polygon1.vertices[i].y;

    polygon2.vertices.resize(n2);
    for (int i = 0; i < n2; ++i)
        cin >> polygon2.vertices[i].x >> polygon2.vertices[i].y;

    string okResp;
    cin >> okResp;

    PreProcess();
    cout << "OK" << endl;

    cin >> m;
    testCases.resize(m);

    for (int i = 0; i < m; ++i)
        cin >> testCases[i].x >> testCases[i].y;

    cin >> okResp;

    cout << m << endl;
    for (int i = 0; i < m; ++i) {
        Vector2D res = GenSolution(testCases[i]);
        cout << fixed << setprecision(5) << res.x << " " << res.y << endl;
    }

    cout << "OK" << endl;
    return 0;
}