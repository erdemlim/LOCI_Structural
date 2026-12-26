#ifndef SLD_BOUNDARY_H
#define SLD_BOUNDARY_H
#include <Loci.h>

// Closure of one boundary face:  grad w = G_t + q (x) n  at the face, with G_t the
// tangential gradient and q = dw/dn, from the traction law
//     t = mu q + (mu+lambda)(q.n) n + c ,   c = mu G_t^T.n + lambda tr(G_t) n
// and  w_f - w_C = G_t.d + (d.n) q ,   d = facecenter - cellcenter.
struct sldFaceClosure {
  typedef Loci::real_t R ;
  typedef Loci::vector3d<R> V ;
  V g[3] ;      // tangential gradient of u, v, w at the face
  V q ;         // normal derivative
  V t ;         // traction
  V jump ;      // w_f - w_C

  // G = face gradient of (u,v,w); its normal part is discarded
  void setTangential(const V *G, const V &n) {
    for(int k=0;k<3;++k) g[k] = G[k] - dot(G[k],n)*n ;
  }
  V coupling(const V &n, R mu, R lambda) const {
    return mu*(n.x*g[0] + n.y*g[1] + n.z*g[2]) + lambda*(g[0].x + g[1].y + g[2].z)*n ;
  }
  // mask[k] = 1: displacement wB[k] given; otherwise traction tB[k] given
  void prescribed(const V &mask, const V &wB, const V &tB, const V &wC,
                  const V &d, const V &n, R mu, R lambda) {
    const R dn = dot(d,n), ml = mu + lambda ;
    const V s(dot(g[0],d),dot(g[1],d),dot(g[2],d)) ;
    const V c = coupling(n,mu,lambda) ;
    R qnFix = 0., rn = 0., nn = 0. ;
    for(int k=0;k<3;++k)
      if(mask[k] > 0.5) { q[k] = (wB[k] - wC[k] - s[k])/dn ; qnFix += q[k]*n[k] ; }
    for(int k=0;k<3;++k)
      if(mask[k] <= 0.5) { rn += (tB[k] - c[k] - ml*qnFix*n[k])*n[k] ; nn += n[k]*n[k] ; }
    const R qn = qnFix + rn/(mu + ml*nn) ;   // rank-one system, closed form
    for(int k=0;k<3;++k)
      if(mask[k] > 0.5) { t[k] = mu*q[k] + ml*qn*n[k] + c[k] ; jump[k] = wB[k] - wC[k] ; }
      else { q[k] = (tB[k] - c[k] - ml*qn*n[k])/mu ; t[k] = tB[k] ; jump[k] = s[k] + dn*q[k] ; }
  }
  // w.n = 0 and d(w_t)/dn = 0
  void symmetry(const V &wC, const V &d, const V &n, R mu, R lambda) {
    const V gd(dot(g[0],d),dot(g[1],d),dot(g[2],d)) ;
    const R qn = -(dot(wC,n) + dot(gd,n))/dot(d,n) ;
    q = qn*n ;
    t = ((2.*mu + lambda)*qn + lambda*(g[0].x + g[1].y + g[2].z))*n ;
    jump = gd - dot(gd,n)*n - dot(wC,n)*n ;
  }
  // q from a known traction
  void fromTraction(const V &traction, const V &n, R mu, R lambda) {
    const V r = traction - coupling(n,mu,lambda) ;
    q = (r - ((mu + lambda)/(2.*mu + lambda))*dot(r,n)*n)/mu ;
    t = traction ;
  }
} ;
#endif
