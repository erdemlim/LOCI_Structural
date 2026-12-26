#ifndef SLD_FIELD_H
#define SLD_FIELD_H
#include <Loci.h>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

// Values that may depend on the position: a number, or a formula in quotes, e.g.
//   sldTWall=[0,"1e6*(1-y/0.2)",0]
// Formula: + - * / ^ ( ), x y z pi, sin cos tan asin acos atan sinh cosh tanh exp
// log (natural) log10 sqrt abs, and pow(a,b) min(a,b) max(a,b).
// Loci's own expression class is not used: it cannot evaluate -x or x^2 and accepts
// unbalanced parentheses.
class sldExpr {
  enum Op {NUM,X,Y,Z,ADD,SUB,MUL,DIV,POW,NEG,FUN1,FUN2} ;
  struct Item { Op op ; double v ; int f ; } ;
  std::vector<Item> code ;             // postfix
  std::string s ;
  size_t p ;
  static const char *fun1(int i) {
    static const char *n[] = {"sin","cos","tan","asin","acos","atan","sinh","cosh","tanh","exp","log","log10","sqrt","abs",0} ;
    return n[i] ;
  }
  static const char *fun2(int i) { static const char *n[] = {"pow","min","max",0} ; return n[i] ; }
  void put(Op o, double v=0., int f=0) { Item i ; i.op = o ; i.v = v ; i.f = f ; code.push_back(i) ; }
  void fail(const std::string &m) const {
    std::ostringstream o ;
    o << "formula \"" << s << "\", position " << p+1 << ": " << m ;
    throw Loci::StringError(o.str()) ;
  }
  char peek() { while(p < s.size() && std::isspace((unsigned char)s[p])) ++p ; return p < s.size() ? s[p] : 0 ; }
  bool take(char c) { if(peek() != c) return false ; ++p ; return true ; }
  void need(char c) { if(!take(c)) fail(std::string("expected '") + c + "'") ; }
  void sum()  { prod() ; for(;;) { if(take('+')) { prod() ; put(ADD) ; } else if(take('-')) { prod() ; put(SUB) ; } else return ; } }
  void prod() { sign() ; for(;;) { if(take('*')) { sign() ; put(MUL) ; } else if(take('/')) { sign() ; put(DIV) ; } else return ; } }
  void sign() { if(take('-')) { sign() ; put(NEG) ; } else if(take('+')) sign() ; else power() ; }
  void power() { atom() ; if(take('^')) { sign() ; put(POW) ; } }     // -x^2 = -(x^2)
  void atom() {
    const char c = peek() ;
    if(c == '(') { ++p ; sum() ; need(')') ; return ; }
    if(std::isdigit((unsigned char)c) || c == '.') {
      const char *b = s.c_str()+p ; char *e ;
      const double v = std::strtod(b,&e) ;
      if(e == b) fail("not a number") ;
      p += e-b ; put(NUM,v) ; return ;
    }
    if(!std::isalpha((unsigned char)c)) fail(c ? "expected a value" : "unexpected end") ;
    const size_t b = p ;
    while(p < s.size() && std::isalnum((unsigned char)s[p])) ++p ;
    const std::string n = s.substr(b,p-b) ;
    if(n == "x") { put(X) ; return ; }
    if(n == "y") { put(Y) ; return ; }
    if(n == "z") { put(Z) ; return ; }
    if(n == "pi") { put(NUM,M_PI) ; return ; }
    for(int i=0;fun1(i);++i) if(n == fun1(i)) { need('(') ; sum() ; need(')') ; put(FUN1,0.,i) ; return ; }
    for(int i=0;fun2(i);++i) if(n == fun2(i)) { need('(') ; sum() ; need(',') ; sum() ; need(')') ; put(FUN2,0.,i) ; return ; }
    p = b ; fail("unknown name '" + n + "'") ;
  }
public:
  sldExpr() : p(0) {}
  explicit sldExpr(const std::string &str) : s(str), p(0) { sum() ; if(peek()) fail("unexpected text") ; }
  double operator()(double x, double y, double z) const {
    std::vector<double> st ;
    st.reserve(code.size()) ;
    for(size_t i=0;i<code.size();++i) {
      const Item &c = code[i] ;
      if(c.op == NUM) { st.push_back(c.v) ; continue ; }
      if(c.op == X) { st.push_back(x) ; continue ; }
      if(c.op == Y) { st.push_back(y) ; continue ; }
      if(c.op == Z) { st.push_back(z) ; continue ; }
      double b = st.back() ;
      if(c.op == NEG) { st.back() = -b ; continue ; }
      if(c.op == FUN1) {
        switch(c.f) {
        case 0: b = std::sin(b) ; break ;    case 1: b = std::cos(b) ; break ;    case 2: b = std::tan(b) ; break ;
        case 3: b = std::asin(b) ; break ;   case 4: b = std::acos(b) ; break ;   case 5: b = std::atan(b) ; break ;
        case 6: b = std::sinh(b) ; break ;   case 7: b = std::cosh(b) ; break ;   case 8: b = std::tanh(b) ; break ;
        case 9: b = std::exp(b) ; break ;    case 10: b = std::log(b) ; break ;   case 11: b = std::log10(b) ; break ;
        case 12: b = std::sqrt(b) ; break ;  default: b = std::fabs(b) ;
        }
        st.back() = b ; continue ;
      }
      st.pop_back() ;
      double &a = st.back() ;
      switch(c.op) {
      case ADD: a += b ; break ;  case SUB: a -= b ; break ;  case MUL: a *= b ; break ;  case DIV: a /= b ; break ;
      case POW: a = std::pow(a,b) ; break ;
      default:  a = (c.f == 0) ? std::pow(a,b) : (c.f == 1) ? std::min(a,b) : std::max(a,b) ;
      }
    }
    return st.back() ;
  }
} ;

// Parsed formulas are kept; the rules that call this use option(disable_threading).
inline const sldExpr &sldFormula(const std::string &s) {
  static std::map<std::string,sldExpr> known ;
  std::map<std::string,sldExpr>::iterator i = known.find(s) ;
  if(i == known.end()) i = known.insert(std::make_pair(s,sldExpr(s))).first ;
  return i->second ;
}
// One value: number (SI), number with unit, or formula
inline double sldValue(const Loci::option_values &v, const std::string &name, const char *unit,
                       const Loci::vector3d<double> &pos) {
  double r = 0. ;
  if(v.type_of() == Loci::REAL) v.get_value(r) ;
  else if(v.type_of() == Loci::STRING) { std::string s ; v.get_value(s) ; r = sldFormula(s)(pos.x,pos.y,pos.z) ; }
  else if(v.type_of() == Loci::UNIT_VALUE) {
    Loci::UNIT_type u ; v.get_value(u) ;
    if(!u.is_compatible(unit)) throw Loci::StringError(name + ": unit is not compatible with " + unit) ;
    r = u.get_value_in(unit) ;
  }
  else throw Loci::StringError(name + ": expected a number or a formula in quotes") ;
  return r ;
}
inline double sldScalarOption(const Loci::options_list &o, const std::string &name, const char *unit,
                              const Loci::vector3d<double> &pos) {
  return sldValue(o.getOption(name),name,unit,pos) ;
}
inline Loci::vector3d<double> sldVectorOption(const Loci::options_list &o, const std::string &name, const char *unit,
                                              const Loci::vector3d<double> &pos) {
  Loci::options_list::arg_list a ;
  if(o.getOptionValueType(name) == Loci::LIST) o.getOption(name,a) ;
  if(a.size() != 3) throw Loci::StringError(name + ": expected three values, [a,b,c]") ;
  return Loci::vector3d<double>(sldValue(a[0],name,unit,pos),sldValue(a[1],name,unit,pos),sldValue(a[2],name,unit,pos)) ;
}
// Syntax check without evaluating (a formula may be singular away from its surface)
inline void sldCheckOption(const Loci::options_list &o, const std::string &name, bool vector) {
  Loci::options_list::arg_list a ;
  if(vector) {
    if(o.getOptionValueType(name) == Loci::LIST) o.getOption(name,a) ;
    if(a.size() != 3) throw Loci::StringError(name + ": expected three values, [a,b,c]") ;
  }
  else a.push_back(o.getOption(name)) ;
  for(size_t i=0;i<a.size();++i) {
    if(a[i].type_of() == Loci::STRING) { std::string s ; a[i].get_value(s) ; sldFormula(s) ; }
    else if(a[i].type_of() != Loci::REAL && a[i].type_of() != Loci::UNIT_VALUE)
      throw Loci::StringError(name + ": expected a number or a formula in quotes") ;
  }
}
#endif
