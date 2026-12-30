#include <numeric>
#include <exception>
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <Rcpp.h>
#include "thread_utils.h"

using namespace Rcpp;



static void scissor_normalize_omega(Eigen::SparseMatrix<double>& omega,
                                    const Eigen::VectorXi& sgn) {
  Eigen::VectorXd degree = Eigen::VectorXd::Zero(sgn.size());
  for (int i = 0; i < sgn.size(); ++i) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(omega, i); it; ++it) {
      degree(i) += it.value();
    }
  }
  for (int i = 0; i < sgn.size(); ++i) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(omega, i); it; ++it) {
      const int j = it.index();
      it.valueRef() = it.value() * sgn(i) * sgn(j) / std::sqrt(degree(i) * degree(j));
    }
  }
}

List OmegaSC(Eigen::SparseMatrix<double>& OmegaS, Eigen::VectorXi& sgn);

// [[Rcpp::export]]
List OmegaC(Eigen::MatrixXd& Omega, Eigen::VectorXi& sgn) {
  Eigen::SparseMatrix<double> sparse = Omega.sparseView();
  return OmegaSC(sparse, sgn);
}

// [[Rcpp::export]]
List OmegaSC(Eigen::SparseMatrix<double>& OmegaS, Eigen::VectorXi& sgn) {
  scissor_normalize_omega(OmegaS, sgn);
  const int p = sgn.size();
  Eigen::VectorXi nadj(p);
  for (int i = 0; i < p; ++i) {
    nadj(i) = OmegaS.outerIndexPtr()[i + 1] - OmegaS.outerIndexPtr()[i];
  }
  Eigen::MatrixXi loc = Eigen::MatrixXi::Zero(nadj.maxCoeff(), p);
  for (int i = 0; i < p; ++i) {
    if (nadj(i) == 0) continue;
    const int* rows = OmegaS.innerIndexPtr() + OmegaS.outerIndexPtr()[i];
    for (int j = 0; j < nadj(i); ++j) loc(j, i) = rows[j];
  }
  return List::create(Named("nadj") = nadj, Named("loc") = loc, Named("Omega") = OmegaS);
}

static double scissor_active_penalty(const Eigen::SparseMatrix<double>& omega, int i,
                                     const Eigen::VectorXd& beta,
                                     const Eigen::VectorXi& active) {
  double value = 0.0;
  for (Eigen::SparseMatrix<double>::InnerIterator it(omega, i); it; ++it) {
    const int j = it.index();
    if (active(j) == 1) value += beta(j) * it.value();
  }
  return value;
}

Eigen::VectorXd cvTrimLmC(Eigen::VectorXd beta, int nn, int nn2, Eigen::VectorXi loco,
                          Eigen::MatrixXd XF, Eigen::VectorXd yF, int NF, double a0) {
  int i, j;
  Eigen::VectorXd RSS, xbF=Eigen::VectorXd::Zero(NF);

  yF=yF.array()-a0;

  if(nn2>0){
    RSS.setZero(nn2);

      if(nn==0){
        RSS(0)=yF.squaredNorm();
      }else{
        for(i=0;i<nn;i++){
          j=loco(i);
          xbF+=XF.col(j)*beta(i);
            RSS(i)=(yF-xbF).squaredNorm();
        }
      }

    if(nn2>nn && nn>0){
      for(i=nn;i<nn2;i++){RSS(i)=RSS(nn-1);}
    }

    if(nn2>nn && nn==0){
      for(i=nn;i<nn2;i++){RSS(i)=RSS(0);}
    }

  }else{
    RSS.setZero(1);
    RSS(0)=yF.squaredNorm();
  }

  return(RSS);
}







static void scissor_refine_support(
    const Eigen::MatrixXd& x, const Eigen::SparseMatrix<double>& graph,
    const std::vector<int>& selected, const Eigen::VectorXd& curvature,
    double l1, double l2, double tolerance, Eigen::VectorXd& beta,
    Eigen::VectorXd& residual, Eigen::VectorXd& neighbors) {
  const int n = x.rows(), p = x.cols();
  std::vector<int> support;
  for (int j : selected) if (beta[j] != 0) support.push_back(j);
  if (support.size() > 1) {
    Eigen::VectorXd r = Eigen::VectorXd::Zero(p);
    Eigen::VectorXd direction = Eigen::VectorXd::Zero(p);
    Eigen::VectorXd step = Eigen::VectorXd::Zero(p);
    Eigen::VectorXd product(p), projection(n);
    double rz = 0;
    for (int j : support) {
      r[j] = x.col(j).dot(residual) / n + l2 * (neighbors[j] - beta[j]) - std::copysign(l1, beta[j]);
      direction[j] = r[j] / (curvature[j] + l2);
      rz += direction[j] * r[j];
    }
    for (int iteration = 0; iteration < 48 && rz > 0; ++iteration) {
      projection.setZero();
      for (int j : support) projection.noalias() += direction[j] * x.col(j);
      double denom = 0;
      for (int j : support) {
        double peer = 0;
        for (Eigen::SparseMatrix<double>::InnerIterator edge(graph, j); edge; ++edge)
          peer += direction[edge.row()] * edge.value();
        product[j] = x.col(j).dot(projection) / n + l2 * (direction[j] - peer);
        denom += product[j] * direction[j];
      }
      if (!(denom > 0)) break;
      double scale = rz / denom;
      int hit = -1;
      for (int j : support) {
        if (beta[j] * direction[j] >= 0) continue;
        const double bound = -(beta[j] + step[j]) / direction[j];
        if (bound <= scale) {
          scale = std::max(0.0, bound);
          hit = j;
        }
      }
      double next = 0, worst = 0;
      for (int j : support) {
        step[j] += scale * direction[j];
        r[j] -= scale * product[j];
        next += r[j] * r[j] / (curvature[j] + l2);
        worst = std::max(worst, std::abs(r[j]));
      }
      if (hit >= 0) {
        step[hit] = -beta[hit];
        break;
      }
      if (worst <= tolerance * 0.25) break;
      for (int j : support)
        direction[j] = r[j] / (curvature[j] + l2) + (next / rz) * direction[j];
      rz = next;
    }
    for (int j : support) {
      beta[j] += step[j];
      residual.noalias() -= step[j] * x.col(j);
    }
    neighbors.noalias() = graph * beta;
  }
}

static void scissor_gaussian_path(
    Eigen::MatrixXd& x, Eigen::VectorXd& y,
    const Eigen::SparseMatrix<double>& graph, double alpha,
    const Eigen::VectorXd& lambda, double tolerance, int maxit,
    Eigen::MatrixXd& path, Eigen::VectorXd& scores, Eigen::VectorXi& flags,
    const Eigen::MatrixXd* test = nullptr, const Eigen::VectorXd* response = nullptr,
    Eigen::VectorXd* intercepts = nullptr, int keep = -1, Eigen::VectorXi* counts = nullptr, bool interruptible = true) {
  const int n = x.rows(), p = x.cols();
  const Eigen::RowVectorXd means = x.colwise().mean();
  const double center = y.mean();
  x.rowwise() -= means;
  y.array() -= center;
  const double total = y.squaredNorm();
  const Eigen::VectorXd curvature = x.colwise().squaredNorm().transpose() / n;
  Eigen::VectorXd residual = y;
  Eigen::VectorXd beta = Eigen::VectorXd::Zero(p);
  Eigen::VectorXi active = Eigen::VectorXi::Zero(p);
  std::vector<int> selected;
  Eigen::VectorXd neighbors = Eigen::VectorXd::Zero(p);
  for (int k = 0; k < lambda.size(); ++k) {
    if (interruptible) Rcpp::checkUserInterrupt();
    const double l1 = lambda[k] * alpha, l2 = lambda[k] * (1.0 - alpha);
    auto gradient = [&](int j) {
      return x.col(j).dot(residual) / n +
        l2 * (neighbors[j] - beta[j]);
    };
    auto screen = [&]() {
      bool added = false;
      for (int j = 0; j < p; ++j) {
        if (!active[j] && std::abs(gradient(j)) > l1) {
          selected.push_back(j);
          active[j] = 1;
          added = true;
        }
      }
      return added;
    };
    screen();
    bool converged = false;
    for (int sweep = 0; sweep < maxit; ++sweep) {
      if (interruptible && (sweep & 255) == 255) Rcpp::checkUserInterrupt();
      double change = 0;
      for (int j : selected) {
        const double h = curvature[j] + l2;
        if (h == 0) continue;
        const double z = gradient(j) + h * beta[j];
        const double value = std::copysign(std::max(0.0, std::abs(z) - l1), z) / h;
        const double delta = beta[j] - value;
        if (delta != 0) {
          residual.noalias() += delta * x.col(j);
          for (Eigen::SparseMatrix<double>::InnerIterator edge(graph, j); edge; ++edge)
            neighbors[edge.row()] -= delta * edge.value();
          beta[j] = value;
          change = std::max(change, std::abs(delta) * h);
        }
      }
      if (change > tolerance && sweep + 1 < maxit) {
        if (sweep % 2 == 1) {
          selected.erase(std::remove_if(selected.begin(), selected.end(), [&](int j) {
            if (beta[j] != 0) return false;
            active[j] = 0;
            return true;
          }), selected.end());
          scissor_refine_support(x, graph, selected, curvature, l1, l2, tolerance,
                                  beta, residual, neighbors);
        }
        continue;
      }
      residual = y;
      neighbors.noalias() = graph * beta;
      for (int j : selected) {
        if (beta[j] != 0) residual.noalias() -= beta[j] * x.col(j);
      }
      if (screen()) continue;
      double violation = 0;
      for (int j : selected) {
        const double g = gradient(j);
        violation = std::max(violation, beta[j] == 0 ? std::abs(g) - l1 :
          std::abs(g - std::copysign(l1, beta[j])));
      }
      if (violation <= tolerance) {
        converged = true;
        break;
      }
    }
    if (!residual.allFinite() || !beta.allFinite()) throw std::runtime_error("Nonfinite Gaussian Scissor fit.");
    flags[k] = converged ? 0 : 1;
    if (keep == k) path.col(0) = beta;
    if (keep < 0 && path.cols()) path.col(k) = beta;
    if (counts) (*counts)[k] = (beta.array() != 0.0).count();
    if (!test) {
      scores[k] = total > 0 ? 1.0 - residual.squaredNorm() / total : NA_REAL;
    } else {
      const double intercept = center - means.dot(beta);
      if (intercepts) (*intercepts)[k] = intercept;
      Eigen::VectorXd errors = response->array() - intercept;
      for (int j : selected) {
        if (beta[j] != 0) errors.noalias() -= beta[j] * test->col(j);
      }
      scores[k] = errors.squaredNorm();
    }
  }
}

double maxLambdaCoxC(Eigen::MatrixXd X, Eigen::VectorXd tevent, int N,
                     Eigen::VectorXi nevent, Eigen::VectorXi nevent1, Eigen::VectorXi loc1,
                     int n, double alpha, Eigen::VectorXd wbeta, int N0, int p){
  int i, j, q;
  double denS=N, c1=0.0;
  Eigen::VectorXd lli(N);
  double LiMax=0.0, LiMaxi=0.0;

  for(i=0;i<n;i++){
    c1+=(nevent1(i)/denS);denS-=nevent(i);
    for(j=loc1(i)-1, q=0;q<nevent(i);j++, q++){lli(j)=tevent(j)-c1;}
  }


  for (i=0; i<p; ++i) {
    if (wbeta(i) > 0.0) {
      LiMaxi=std::abs(lli.transpose()*X.col(i))/wbeta(i);
      if (LiMaxi > LiMax) {
        LiMax=LiMaxi;
      }
    }
  }

  LiMax=LiMax/N0/alpha;

  return(LiMax);
}



void dletaCm(Eigen::VectorXd& exb, Eigen::VectorXd& tevent, int& N,
               Eigen::VectorXi& nevent, Eigen::VectorXi& nevent1, Eigen::VectorXi& loc1,
               int& n, Eigen::VectorXd& pl1, Eigen::VectorXd& pl2, int& ifast, int& itwo){
    int i, j, q, ipl2=0;
    double denSi, c1=0.0, c2=0.0;
    Eigen::VectorXd denS(n);

    if(ifast==0 || itwo==1)goto two;
    denSi=exb.sum();
    for(i=0;i<n;++i){
      c1+=(nevent1(i)/denSi);c2+=(nevent1(i)/pow(denSi, 2));
      for(j=loc1(i)-1, q=0;q<nevent(i);j++, q++){
        denSi-=exb(j);
        pl1(j)=tevent(j)-exb(j)*c1;
        pl2(j)=exb(j)*(c1-exb(j)*c2);
        if(pl2(j)<=0.0)ipl2=1;
      }
    }
    if(ipl2==1){itwo=1;if(ifast==0){goto two;}}
    return;

    two:
      denSi=0.0;c1=0.0;c2=0.0;
    for(i=n-1;i>=0;--i){
      for(j=loc1(i)-1, q=0;q<nevent(i);j++, q++){denSi+=exb(j);}
      denS(i)=denSi;
    }
    for(i=0;i<n;++i){
      c1+=(nevent1(i)/denS(i));c2+=(nevent1(i)/pow(denS(i), 2));
      for(j=loc1(i)-1, q=0;q<nevent(i);j++, q++){
        pl1(j)=tevent(j)-exb(j)*c1;
        pl2(j)=exb(j)*(c1-exb(j)*c2);
    }
  }
}

double pletaCm(Eigen::VectorXd& xb, Eigen::VectorXd& exb, Eigen::VectorXi& nevent,
               Eigen::VectorXi& nevent1, Eigen::VectorXi& loc1, int& n, int& ifast, int& itwo){
  int i, j, q, iSS=0;
  double ll=0.0, SSi;
  Eigen::VectorXd SS(n);

  if(ifast==0 || itwo==1)goto two;
  SSi=exb.sum();
  for(i=0;i<n;++i){
    if(SSi<=0.0)iSS=1;
    for(j=loc1(i)-1, q=0;q<nevent1(i);j++, q++){ll+=xb(j);}
    ll-=nevent1(i)*log(SSi);
    for(j=loc1(i)-1, q=0;q<nevent(i);j++, q++){SSi-=exb(j);}
  }
  if(iSS==1){itwo=1;if(ifast==0){goto two;}}
  return(ll);

  two:
    ll=0.0;SSi=0.0;
    for(i=n-1;i>=0;--i){
      for(j=loc1(i)-1, q=0;q<nevent(i);j++, q++){SSi+=exb(j);}
      SS(i)=SSi;
    }
    for(i=0;i<n;++i){
      for(j=loc1(i)-1, q=0;q<nevent1(i);j++, q++){
        ll+=xb(j)-log(SS(i));
      }
    }
    return(ll);
}


// [[Rcpp::export]]
Eigen::VectorXd cvTrimCoxC(Eigen::VectorXd beta, int nn, int nn2, Eigen::VectorXi loco,
                           Eigen::MatrixXd XF, int NF,
                           Eigen::VectorXi neventF, Eigen::VectorXi nevent1F, Eigen::VectorXi loc1F, int nF,
                           Eigen::MatrixXd X, int N,
                           Eigen::VectorXi nevent, Eigen::VectorXi nevent1, Eigen::VectorXi loc1, int n,
                           int ifast, int itwo){
  int i, j;
  double lli, lfi;
  Eigen::VectorXd cv, xb=Eigen::VectorXd::Zero(N), xbF=Eigen::VectorXd::Zero(NF);
  Eigen::VectorXd exb(N), exbF(NF);

  if(nn2>0){
    cv.setZero(nn2);

    if(nn==0){
      exb=(xb.array()).exp();
      lli=pletaCm(xb, exb, nevent, nevent1, loc1, n, ifast, itwo);
      exbF=(xbF.array()).exp();
      lfi=pletaCm(xbF, exbF, neventF, nevent1F, loc1F, nF, ifast, itwo);
      cv(0)=lfi-lli;

    }else{
      for(i=0;i<nn;i++){
        j=loco(i);
        xb+=X.col(j)*beta(i);exb=(xb.array()).exp();
        lli=pletaCm(xb, exb, nevent, nevent1, loc1, n, ifast, itwo);
        xbF+=XF.col(j)*beta(i);exbF=(xbF.array()).exp();
        lfi=pletaCm(xbF, exbF, neventF, nevent1F, loc1F, nF, ifast, itwo);
        cv(i)=lfi-lli;
      }
    }

    if(nn2>nn && nn>0){
      for(i=nn;i<nn2;i++){cv(i)=cv(nn-1);}
    }

    if(nn2>nn && nn==0){
      for(i=nn;i<nn2;i++){cv(i)=cv(0);}
    }

  }else{
    cv.setZero(1);

    exb=(xb.array()).exp();
    lli=pletaCm(xb, exb, nevent, nevent1, loc1, n, ifast, itwo);
    exbF=(xbF.array()).exp();
    lfi=pletaCm(xbF, exbF, neventF, nevent1F, loc1F, nF, ifast, itwo);
    cv(0)=lfi-lli;
  }

  return(cv);
}


  // [[Rcpp::export]]
List EnetCoxC(Eigen::MatrixXd X, Eigen::VectorXd tevent,
              double alpha, Eigen::VectorXd lambda, int nlambda, int ilambda, Eigen::VectorXd wbeta,
              int N, Eigen::VectorXi nevent, Eigen::VectorXi nevent1, Eigen::VectorXi loc1,
              int n, int p, int N0, double thresh, int maxit, int ifast){

  int i, j, it, il, iadd, ia=0, itwo=0;
  double lambda2, lambda2i, zi, obj0, obj1, ll0, ll1, b0, db0, PLi, PLi2, objQi, objQj;
  Eigen::VectorXd beta0=Eigen::VectorXd::Zero(p);
  Eigen::MatrixXd Betas=Eigen::MatrixXd::Zero(p, nlambda),BetasSTD=Eigen::MatrixXd::Zero(p,nlambda);
  Eigen::VectorXd lambda1(p), lambda1i(p), locbeta(nlambda);
  Eigen::VectorXi active=Eigen::VectorXi::Zero(p), iactive=Eigen::VectorXi::Zero(p);
  Eigen::VectorXi flag=Eigen::VectorXi::Zero(nlambda);
  Eigen::VectorXd exb=Eigen::VectorXd::Constant(N, 1.0), xb=Eigen::VectorXd::Zero(N);
  Eigen::VectorXd pl1(N), pl2(N);
  Eigen::VectorXd mX(p);
  double lambdaMax;

  for (i=0;i<p;++i) {
    mX(i)=X.col(i).mean();
    X.col(i)=X.col(i).array()-mX(i);
  }

  if (ilambda == 1) {
    if (alpha > 0.0) {
      lambdaMax=maxLambdaCoxC(X, tevent, N, nevent, nevent1, loc1, n, alpha, wbeta, N0, p);
    } else {
      lambdaMax=maxLambdaCoxC(X, tevent, N, nevent, nevent1, loc1, n, 0.001, wbeta, N0, p);
    }
    lambda=lambda.array()*lambdaMax;
  }


  dletaCm(exb, tevent, N, nevent, nevent1, loc1, n, pl1, pl2, ifast, itwo);
  ll0=pletaCm(xb, exb, nevent, nevent1, loc1, n, ifast, itwo);
  obj0=-ll0/N0;

  for(il=0;il<nlambda;++il){
    lambda1=lambda(il)*alpha*wbeta; lambda2=lambda(il)*(1.0-alpha);
    lambda1i=lambda1*N0; lambda2i=lambda2*N0;

    for(i=0;i<p;++i){
      if(iactive(i)==0){
        PLi=pl1.dot(X.col(i));
        if(std::abs(PLi)>lambda1i(i)){
          active(ia)=i;iactive(i)=1;++ia;
        }
      }
    }

    it=0;
    local:
      while(1){
        ++it;

        objQi=0.0;objQj=0.0;
        for(i=0;i<ia;++i){
          j=active(i);
          PLi2=pl2.dot(X.col(j).cwiseAbs2());
          zi=beta0(j)*PLi2+pl1.dot(X.col(j));
          if(zi>lambda1i(j)){
            b0=(zi-lambda1i(j))/(lambda2i+PLi2);
            db0=beta0(j)-b0;beta0(j)=b0;
            pl1+=(pl2.cwiseProduct(X.col(j)))*db0;
            xb-=db0*X.col(j);
            objQj+=std::abs(b0)*lambda1(j);
            objQi+=pow(b0, 2);
          }else if(zi<-lambda1i(j)){
            b0=(zi+lambda1i(j))/(lambda2i+PLi2);
            db0=beta0(j)-b0;beta0(j)=b0;
            pl1+=(pl2.cwiseProduct(X.col(j)))*db0;
            xb-=db0*X.col(j);
            objQj+=std::abs(b0)*lambda1(j);
            objQi+=pow(b0, 2);
          }else{
            b0=0.0;
            if(beta0(j)!=b0){
              db0=beta0(j)-b0;beta0(j)=b0;
              pl1+=(pl2.cwiseProduct(X.col(j)))*db0;
              xb-=db0*X.col(j);
            }
          }
        }

        ll1=ll0;obj1=obj0;
        exb=(xb.array()).exp();
        ll0=pletaCm(xb, exb, nevent, nevent1, loc1, n, ifast, itwo);
        if(ifast==1 && itwo==1)goto exit;
        obj0=-ll0/N0+objQj+objQi*lambda2/2.0;

        if(std::abs(ll1-ll0)<std::abs(thresh*ll1)){flag(il)=0;break;}
        if(std::abs(obj1-obj0)<std::abs(thresh*obj1)){flag(il)=0;break;}
        if(obj0!=obj0){flag(il)=2;goto exit;}
        if(it>=maxit){flag(il)=1;goto exit;}

        dletaCm(exb, tevent, N, nevent, nevent1, loc1, n, pl1, pl2, ifast, itwo);
        if(ifast==1 && itwo==1)goto exit;
      }

    dletaCm(exb, tevent, N, nevent, nevent1, loc1, n, pl1, pl2, ifast, itwo);
    if(ifast==1 && itwo==1)goto exit;
    iadd=0;
    for(i=0;i<p;++i){
      if(iactive(i)==0){
        PLi=pl1.dot(X.col(i));
        if(std::abs(PLi)>lambda1i(i)){
          active(ia)=i;iactive(i)=1;++ia;iadd=1;
        }
      }
    }
    if(iadd==1){goto local;}

    locbeta(il)=ll0;
    BetasSTD.col(il)=beta0;
    Betas.col(il)=beta0.array();
  }

  exit:
  if(ifast==1 && itwo==1 && il>0)--il;
  return(List::create(Named("Beta")=Betas, Named("BetaSTD")=BetasSTD, Named("flag")=flag,
                      Named("lambda")=lambda, Named("ll")=locbeta, Named("nlambda")=il));
}


// [[Rcpp::export]]
List cvEnetCoxC(Eigen::MatrixXd X, Eigen::VectorXd tevent,
                double alpha, Eigen::VectorXd lambda, int nlambda, Eigen::VectorXd wbeta,
                int N, Eigen::VectorXi nevent, Eigen::VectorXi nevent1, Eigen::VectorXi loc1,
                int n, int p, int N0, double thresh, int maxit, int ifast, Eigen::MatrixXd XF,
                int NF, Eigen::VectorXi neventF, Eigen::VectorXi nevent1F, Eigen::VectorXi loc1F, int nF){

  int i, j, it, il, iadd, ia=0, itwo=0;
  double lambda2, lambda2i, zi, obj0, obj1, ll0, ll1, b0, db0, PLi, PLi2, objQi, objQj;
  Eigen::VectorXd beta0=Eigen::VectorXd::Zero(p);
  Eigen::MatrixXd Betas=Eigen::MatrixXd::Zero(p, nlambda),BetasSTD=Eigen::MatrixXd::Zero(p,nlambda);
  Eigen::VectorXd lambda1(p), lambda1i(p), locbeta(nlambda), locbetaF(nlambda);
  Eigen::VectorXi active=Eigen::VectorXi::Zero(p), iactive=Eigen::VectorXi::Zero(p);
  Eigen::VectorXi flag=Eigen::VectorXi::Zero(nlambda);
  Eigen::VectorXd exb=Eigen::VectorXd::Constant(N, 1.0), xb=Eigen::VectorXd::Zero(N);
  Eigen::VectorXd exbF(NF), xbF(NF);
  Eigen::VectorXd pl1(N), pl2(N);
  Eigen::VectorXd mX(p);
  double mxi;

  for (i=0;i<p;++i) {
    mX(i)=X.col(i).mean();
    X.col(i)=X.col(i).array()-mX(i);

    mxi=XF.col(i).mean();
    XF.col(i)=XF.col(i).array()-mxi;
  }

  dletaCm(exb, tevent, N, nevent, nevent1, loc1, n, pl1, pl2, ifast, itwo);
  ll0=pletaCm(xb, exb, nevent, nevent1, loc1, n, ifast, itwo);
  obj0=-ll0/N0;

  for(il=0;il<nlambda;++il){
    lambda1=lambda(il)*alpha*wbeta; lambda2=lambda(il)*(1.0-alpha);
    lambda1i=lambda1*N0; lambda2i=lambda2*N0;

    for(i=0;i<p;++i){
      if(iactive(i)==0){
        PLi=pl1.dot(X.col(i));
        if(std::abs(PLi)>lambda1i(i)){
          active(ia)=i;iactive(i)=1;++ia;
        }
      }
    }

    it=0;
    local:
      while(1){
        ++it;

        objQi=0.0;objQj=0.0;
        for(i=0;i<ia;++i){
          j=active(i);
          PLi2=pl2.dot(X.col(j).cwiseAbs2());
          zi=beta0(j)*PLi2+pl1.dot(X.col(j));
          if(zi>lambda1i(j)){
            b0=(zi-lambda1i(j))/(lambda2i+PLi2);
            db0=beta0(j)-b0;beta0(j)=b0;
            pl1+=(pl2.cwiseProduct(X.col(j)))*db0;
            xb-=db0*X.col(j);
            objQj+=std::abs(b0)*lambda1(j);
            objQi+=pow(b0, 2);
          }else if(zi<-lambda1i(j)){
            b0=(zi+lambda1i(j))/(lambda2i+PLi2);
            db0=beta0(j)-b0;beta0(j)=b0;
            pl1+=(pl2.cwiseProduct(X.col(j)))*db0;
            xb-=db0*X.col(j);
            objQj+=std::abs(b0)*lambda1(j);
            objQi+=pow(b0, 2);
          }else{
            b0=0.0;
            if(beta0(j)!=b0){
              db0=beta0(j)-b0;beta0(j)=b0;
              pl1+=(pl2.cwiseProduct(X.col(j)))*db0;
              xb-=db0*X.col(j);
            }
          }
        }

        ll1=ll0;obj1=obj0;
        exb=(xb.array()).exp();
        ll0=pletaCm(xb, exb, nevent, nevent1, loc1, n, ifast, itwo);
        if(ifast==1 && itwo==1)goto exit;
        obj0=-ll0/N0+objQj+objQi*lambda2/2.0;

        if(std::abs(ll1-ll0)<std::abs(thresh*ll1)){flag(il)=0;break;}
        if(std::abs(obj1-obj0)<std::abs(thresh*obj1)){flag(il)=0;break;}
        if(obj0!=obj0){flag(il)=2;goto exit;}
        if(it>=maxit){flag(il)=1;goto exit;}

        dletaCm(exb, tevent, N, nevent, nevent1, loc1, n, pl1, pl2, ifast, itwo);
        if(ifast==1 && itwo==1)goto exit;
      }

    dletaCm(exb, tevent, N, nevent, nevent1, loc1, n, pl1, pl2, ifast, itwo);
    if(ifast==1 && itwo==1)goto exit;
    iadd=0;
    for(i=0;i<p;++i){
      if(iactive(i)==0){
        PLi=pl1.dot(X.col(i));
        if(std::abs(PLi)>lambda1i(i)){
          active(ia)=i;iactive(i)=1;++ia;iadd=1;
        }
      }
    }
    if(iadd==1){goto local;}

    locbeta(il)=ll0;
    BetasSTD.col(il)=beta0;
    Betas.col(il)=beta0.array();

    xbF.setZero(NF);
    for(i=0;i<ia;i++){j=active(i);xbF+=XF.col(j)*Betas(j,il);}
    exbF=(xbF.array()).exp();
    locbetaF(il)=pletaCm(xbF, exbF, neventF, nevent1F, loc1F, nF, ifast, itwo);
  }

  exit:
  if(ifast==1 && itwo==1 && il>0)--il;
  return(List::create(Named("Beta")=Betas, Named("BetaSTD")=BetasSTD, Named("flag")=flag,
                      Named("ll")=locbeta, Named("lf")=locbetaF, Named("nlambda")=il));
}



  // [[Rcpp::export]]
List NetCoxC(Eigen::MatrixXd & X, Eigen::VectorXd tevent, double alpha,
             Eigen::VectorXd lambda, int nlambda, int ilambda, Eigen::VectorXd wbeta,
             Eigen::SparseMatrix<double> Omega, Eigen::VectorXi sgn,
             int N, Eigen::VectorXi nevent, Eigen::VectorXi nevent1, Eigen::VectorXi loc1,
             int n, int p, int N0, double thresh, int maxit, int ifast){

  if (Omega.rows() != p || Omega.cols() != p || sgn.size() != p || X.cols() != p ||
      X.rows() != N || tevent.size() != N || wbeta.size() != p || lambda.size() < nlambda)
    stop("Invalid Cox Scissor dimensions.");
  scissor_normalize_omega(Omega, sgn);
  if (N < 1 || p < 1 || nlambda < 1 || n < 1 || n > N || N0 < N || maxit < 1 ||
      !X.allFinite() || !lambda.allFinite() || !wbeta.allFinite() ||
      !(alpha >= 0 && alpha <= 1) || !(thresh > 0) || !std::isfinite(thresh) ||
      lambda.minCoeff() < 0 || nevent.size() != n || nevent1.size() != n || loc1.size() != n)
    stop("Invalid Cox Scissor inputs.");
  int offset = 0;
  for (int i = 0; i < n; ++i) {
    if (loc1[i] != offset + 1 || nevent1[i] < 1 || nevent[i] < nevent1[i] || nevent[i] > N - offset)
      stop("Invalid Cox Scissor risk sets.");
    offset += nevent[i];
  }
  if (offset != N) stop("Incomplete Cox Scissor risk sets.");
  for (int j = 0; j < p; ++j) X.col(j).array() -= X.col(j).mean();
  if (ilambda == 1) {
    lambda *= maxLambdaCoxC(X, tevent, N, nevent, nevent1, loc1, n,
                            alpha > 0 ? alpha : .001, wbeta, N0, p);
  }
  Eigen::MatrixXd path(p, nlambda);
  Eigen::VectorXd beta = Eigen::VectorXd::Zero(p), ll(nlambda);
  Eigen::VectorXd xb = Eigen::VectorXd::Zero(N), score(N), curvature(N), exb(N);
  Eigen::VectorXi active = Eigen::VectorXi::Zero(p);
  Eigen::VectorXi flag = Eigen::VectorXi::Zero(nlambda);
  std::vector<int> support;
  Eigen::VectorXd neighbors(p);
  int fallback = 1;
  for (int k = 0; k < nlambda; ++k) {
    const double l1 = lambda[k] * alpha * N0, l2 = lambda[k] * (1 - alpha) * N0;
    for (int it = 0; ; ++it) {
      if (it % 256 == 0) checkUserInterrupt();
      exb = (xb.array() - xb.maxCoeff()).exp();
      dletaCm(exb, tevent, N, nevent, nevent1, loc1, n, score, curvature, ifast, fallback);
      if (!score.allFinite() || !curvature.allFinite()) stop("Non-finite Cox Scissor derivatives.");
      neighbors.setZero();
      for (int j = 0; j < p; ++j) {
        if (beta[j] == 0.0) continue;
        for (Eigen::SparseMatrix<double>::InnerIterator edge(Omega, j); edge; ++edge)
          neighbors[edge.row()] += beta[j] * edge.value();
      }
      double violation = 0.0;
      for (int j = 0; j < p; ++j) {
        const double g = score.dot(X.col(j)) + l2 * (neighbors[j] - beta[j]);
        const double err = beta[j] == 0.0 ? std::abs(g) - l1 * wbeta[j] :
          std::abs(g - std::copysign(l1 * wbeta[j], beta[j]));
        if (err > 0 && !active[j]) {
          active[j] = 1;
          support.push_back(j);
        }
        violation = std::max(violation, err);
      }
      if (violation <= thresh * N0) break;
      if (it >= maxit) stop("Cox Scissor failed to converge.");
      for (int j : support) {
        const double h = curvature.dot(X.col(j).cwiseAbs2());
        if (h + l2 <= 0.0) continue;
        const double z = beta[j] * h + score.dot(X.col(j)) +
          l2 * scissor_active_penalty(Omega, j, beta, active);
        const double candidate = std::copysign(std::max(0.0, std::abs(z) - l1 * wbeta[j]), z) / (h + l2);
        const double delta = candidate - beta[j];
        if (delta != 0.0) {
          beta[j] = candidate;
          score.array() -= delta * curvature.array() * X.col(j).array();
          xb.noalias() += delta * X.col(j);
        }
      }
    }
    Eigen::VectorXd shifted = xb.array() - xb.maxCoeff();
    ll[k] = pletaCm(shifted, exb, nevent, nevent1, loc1, n, ifast, fallback);
    path.col(k) = beta;
  }
  NumericMatrix result = wrap(path);
  return List::create(Named("Beta")=result, Named("BetaSTD")=result, Named("flag")=flag,
                      Named("lambda")=lambda, Named("ll")=ll, Named("nlambda")=nlambda);
}

// [[Rcpp::export]]
List cvNetCoxC(Eigen::MatrixXd & X, Eigen::VectorXd tevent, double alpha,
               Eigen::VectorXd lambda, int nlambda, Eigen::VectorXd wbeta,
               Eigen::SparseMatrix<double> Omega, Eigen::VectorXi sgn,
               int N, Eigen::VectorXi nevent, Eigen::VectorXi nevent1, Eigen::VectorXi loc1,
               int n, int p, int N0, double thresh, int maxit, int ifast, Eigen::MatrixXd XF,
               int NF, Eigen::VectorXi neventF, Eigen::VectorXi nevent1F, Eigen::VectorXi loc1F, int nF){

  if (XF.cols() != p || XF.rows() != NF) stop("Invalid Cox Scissor validation matrix.");
  List fit = NetCoxC(X, tevent, alpha, lambda, nlambda, 0, wbeta, std::move(Omega), sgn,
                     N, nevent, nevent1, loc1, n, p, N0, thresh, maxit, ifast);
  const int size = as<int>(fit["nlambda"]);
  const NumericMatrix beta = fit["Beta"];
  Eigen::VectorXd lf(size);
  int fallback = 1;
  for (int k = 0; k < size; ++k) {
    Eigen::VectorXd xb = Eigen::VectorXd::Zero(NF);
    for (int j = 0; j < p; ++j)
      if (beta(j, k) != 0.0) xb.noalias() += beta(j, k) * XF.col(j);
    xb.array() -= xb.maxCoeff();
    Eigen::VectorXd exb = xb.array().exp();
    lf[k] = pletaCm(xb, exb, neventF, nevent1F, loc1F, nF, ifast, fallback);
  }
  fit["lf"] = lf;
  return fit;
}

double maxLambdaLogC(Eigen::MatrixXd X, Eigen::VectorXd Z,
                     double alpha, Eigen::VectorXd wbeta, int N0, int p){
  int i;
  double LiMax=0.0, LiMaxi=0.0;

  for (i=0; i<p; ++i) {
    if (wbeta(i) > 0.0) {
      LiMaxi=std::abs(Z.transpose()*X.col(i))/wbeta(i);
      if (LiMaxi > LiMax) {
        LiMax=LiMaxi;
      }
    }
  }

  LiMax=LiMax/N0/alpha;

  return(LiMax);
}


Eigen::VectorXd cvTrimLogC(Eigen::VectorXd beta, int nn, int nn2, Eigen::VectorXi loco,
                           Eigen::MatrixXd XF, Eigen::VectorXd yF, int NF, double threshP) {
  int i, j;
  Eigen::VectorXd Dev(nn2), xbF=Eigen::VectorXd::Zero(NF);
  Eigen::ArrayXd p0(NF);

  const int steps = std::max(nn, std::min(nn2, 1));
  for(i=0;i<steps;i++){
    if (i < nn) xbF += XF.col(loco(i)) * beta(i);

    for (j=0; j<NF; ++j) {
      p0(j)=1.0/(1.0+exp(-xbF(j)));
      if (p0(j) < threshP) {
        p0(j)=threshP;
      } else if (p0(j) > (1.0-threshP)) {
        p0(j)=1.0-threshP;
      }
    }

    Dev(i)=(yF.array()*p0.log()+(1.0-yF.array())*(1.0-p0).log()).sum()*(-2.0);
  }


  if (nn2 > steps) Dev.tail(nn2 - steps).setConstant(Dev(steps - 1));

  return(Dev);
}










List NetLogC(Eigen::MatrixXd X, Eigen::VectorXd y,
             double alpha, Eigen::VectorXd lambda, int nlambda, int ilambda, Eigen::ArrayXd wbeta, Eigen::ArrayXd wbetai,
             const Eigen::SparseMatrix<double>& Omega,
             int p, int N0, double thresh, int maxit, double threshP){

  int  i, j, i2, it=0, il, iadd, ia=0;
  double zi, zi2, b0, db0;
  double lambdaMax;
  Eigen::VectorXd beta0=Eigen::VectorXd::Zero(p);
  Eigen::MatrixXd Beta=Eigen::MatrixXd::Zero(p,nlambda),BetaSTD=Eigen::MatrixXd::Zero(p,nlambda);
  Eigen::VectorXd lambda1(p), lambda2(p);
  Eigen::VectorXi active=Eigen::VectorXi::Zero(p), iactive=Eigen::VectorXi::Zero(p);
  Eigen::VectorXi flag=Eigen::VectorXi::Zero(nlambda);
  double dbMax;

Eigen::VectorXd mX(p), di(p);

  Eigen::VectorXd Z(N0), W(N0);
  Eigen::ArrayXd xb(N0), p0(N0);
  Eigen::MatrixXd X2=Eigen::MatrixXd::Zero(N0,p);

  Eigen::VectorXd LL(nlambda);
  double wi2, xr, ll0;


  mX(0)=0.0;
  X2.col(0)=X2.col(0).array()+1.0;

  for (i=1;i<p;++i) {
    mX(i)=X.col(i).mean();
    X.col(i)=X.col(i).array()-mX(i);
    X2.col(i)=X.col(i).array()*X.col(i).array();
  }


  beta0(0)=log(y.mean()/(1.0-y.mean()));
  iactive(0)=1; active(0)=0; ia=1;
  wbetai(0)=0.0; wbeta(0)=0.0;

  xb=beta0(0)*X.col(0).array();
  for (i2=0; i2<N0; ++i2) {
    p0(i2)=1.0/(1.0+exp(-xb(i2)));
    if (p0(i2) < threshP) {
      p0(i2)=threshP;
    } else if (p0(i2) > (1.0-threshP)) {
      p0(i2)=1.0-threshP;
    }
  }
  Z=(y.array()-p0);
  for(i=0;i<p;++i){
    di(i)=std::abs(Z.dot(X.col(i))/N0);
  }

  ll0=(y.array()*p0.log()+(1.0-y.array())*(1.0-p0).log()).mean();


  if (ilambda == 1) {
    if (alpha > 0.0) {
      lambdaMax=maxLambdaLogC(X, Z, alpha, wbeta, N0, p);
    } else {
      lambdaMax=maxLambdaLogC(X, Z, 0.001, wbeta, N0, p);
    }
    lambda=lambda.array()*lambdaMax;
  }


  for(il=0;il<nlambda;++il){
    lambda1=lambda(il)*alpha*wbeta*wbetai; lambda2=lambda(il)*(1.0-alpha)*wbetai;

    for(i=0;i<p;++i){
      if(iactive(i)==0){
        if(di(i)>lambda1(i)){
          active(ia)=i; iactive(i)=1; ++ia;
        }
      }
    }

    it=0;
    local:
      while(1){
        ++it;

        W=p0*(1.0-p0);
        Z=(y.array()-p0)/W.array();

        dbMax=0.0;
        for(i=0;i<ia;++i){
          j=active(i);

          wi2=W.dot(X2.col(j))/N0;
          xr=(Z.array()*W.array()).matrix().dot(X.col(j));
          zi=xr/N0+wi2*beta0(j);

          zi2 = scissor_active_penalty(Omega, j, beta0, iactive);
          zi+=lambda2(j)*zi2;

          if(zi>lambda1(j)){
            b0=(zi-lambda1(j))/(lambda2(j)+wi2);
            db0=b0-beta0(j); beta0(j)=b0;
          }else if(zi<-lambda1(j)){
            b0=(zi+lambda1(j))/(lambda2(j)+wi2);
            db0=b0-beta0(j); beta0(j)=b0;
          }else{
            b0=0.0; db0=0.0;
            if(beta0(j)!=b0){
              db0=b0-beta0(j); beta0(j)=b0;
            }
          }

          Z-=db0*X.col(j);
          xb+=db0*X.col(j).array();

          dbMax=std::max(dbMax, pow(db0, 2));
        }

        for (i2=0; i2<N0; ++i2) {
          p0(i2)=1.0/(1.0+exp(-xb(i2)));
          if (p0(i2) < threshP) {
            p0(i2)=threshP;
          } else if (p0(i2) > (1.0-threshP)) {
            p0(i2)=1.0-threshP;
          }
        }

        if(dbMax<thresh){flag(il)=0; break;}
        if(it>=maxit){flag(il)=1; break;
        }
      }

    iadd=0;
    Z=(y.array()-p0);
    for(i=0;i<p;++i){
      if(iactive(i)==0){

        di(i)=std::abs(Z.dot(X.col(i))/N0);

        zi2 = scissor_active_penalty(Omega, i, beta0, iactive);
        di(i)+=lambda2(i)*zi2;

        if(di(i)>lambda1(i)){
          active(ia)=i; iactive(i)=1; ++ia; iadd=1;
        }
      }
    }
    if(iadd==1){goto local;}

    LL(il)=(y.array()*p0.log()+(1.0-y.array())*(1.0-p0).log()).mean();

    BetaSTD.col(il)=beta0;
    Beta.col(il)=beta0.array();
    Beta(0,il)=Beta(0,il)-mX.dot(Beta.col(il));

  }

  return(List::create(Named("Beta")=Beta, Named("BetaSTD")=BetaSTD, Named("flag")=flag, Named("it")=it,
                      Named("LL")=LL.head(il), Named("ll0")=ll0,
                      Named("lambda")=lambda, Named("nlambda")=il));
}



List cvNetLogC(Eigen::MatrixXd X, Eigen::VectorXd y,
               double alpha, Eigen::VectorXd lambda, int nlambda, Eigen::ArrayXd wbeta, Eigen::ArrayXd wbetai,
               const Eigen::SparseMatrix<double>& Omega,
               int p, int N0, double thresh, int maxit, Eigen::MatrixXd XF, Eigen::VectorXd yF, int NF, double threshP, bool keep_coefficients){

  int  i, j, i2, it=0, il, iadd, ia=0;
  double zi, zi2, b0, db0;
  Eigen::VectorXd beta0=Eigen::VectorXd::Zero(p);
  Eigen::MatrixXd Beta(p, nlambda), BetaSTD(p, keep_coefficients ? nlambda : 0);
  Eigen::VectorXd lambda1(p), lambda2(p);
  Eigen::VectorXi active=Eigen::VectorXi::Zero(p), iactive=Eigen::VectorXi::Zero(p);
  double dbMax;

Eigen::VectorXd mX(p), di(p);

  Eigen::VectorXd Z(N0), W(N0);
  Eigen::ArrayXd xb(N0), p0(N0);
  Eigen::MatrixXd X2=Eigen::MatrixXd::Zero(N0,p);

  double wi2, xr;

  Eigen::ArrayXd xbF(NF), pF0(NF), LLF(nlambda);

  mX(0)=0.0;
  X2.col(0)=X2.col(0).array()+1.0;

  for (i=1;i<p;++i) {
    mX(i)=X.col(i).mean();
    X.col(i)=X.col(i).array()-mX(i);
    X2.col(i)=X.col(i).array()*X.col(i).array();
  }


  beta0(0)=log(y.mean()/(1.0-y.mean()));
  iactive(0)=1; active(0)=0; ia=1;
  wbetai(0)=0.0; wbeta(0)=0.0;

  xb=beta0(0)*X.col(0).array();
  for (i2=0; i2<N0; ++i2) {
    p0(i2)=1.0/(1.0+exp(-xb(i2)));
    if (p0(i2) < threshP) {
      p0(i2)=threshP;
    } else if (p0(i2) > (1.0-threshP)) {
      p0(i2)=1.0-threshP;
    }
  }
  Z=(y.array()-p0);
  for(i=0;i<p;++i){
    di(i)=std::abs(Z.dot(X.col(i))/N0);
  }



  for(il=0;il<nlambda;++il){
    lambda1=lambda(il)*alpha*wbeta*wbetai; lambda2=lambda(il)*(1.0-alpha)*wbetai;

    for(i=0;i<p;++i){
      if(iactive(i)==0){
        if(di(i)>lambda1(i)){
          active(ia)=i; iactive(i)=1; ++ia;
        }
      }
    }

    it=0;
    local:
      while(1){
        ++it;

        W=p0*(1.0-p0);
        Z=(y.array()-p0)/W.array();

        dbMax=0.0;
        for(i=0;i<ia;++i){
          j=active(i);

          wi2=W.dot(X2.col(j))/N0;
          xr=(Z.array()*W.array()).matrix().dot(X.col(j));
          zi=xr/N0+wi2*beta0(j);

          zi2 = scissor_active_penalty(Omega, j, beta0, iactive);
          zi+=lambda2(j)*zi2;

          if(zi>lambda1(j)){
            b0=(zi-lambda1(j))/(lambda2(j)+wi2);
            db0=b0-beta0(j); beta0(j)=b0;
          }else if(zi<-lambda1(j)){
            b0=(zi+lambda1(j))/(lambda2(j)+wi2);
            db0=b0-beta0(j); beta0(j)=b0;
          }else{
            b0=0.0; db0=0.0;
            if(beta0(j)!=b0){
              db0=b0-beta0(j); beta0(j)=b0;
            }
          }

          Z-=db0*X.col(j);
          xb+=db0*X.col(j).array();

          dbMax=std::max(dbMax, pow(db0, 2));
        }

        for (i2=0; i2<N0; ++i2) {
          p0(i2)=1.0/(1.0+exp(-xb(i2)));
          if (p0(i2) < threshP) {
            p0(i2)=threshP;
          } else if (p0(i2) > (1.0-threshP)) {
            p0(i2)=1.0-threshP;
          }
        }

        if(dbMax<thresh){break;}
        if(it>=maxit){break;
        }
      }

      iadd=0;
    Z=(y.array()-p0);
    for(i=0;i<p;++i){
      if(iactive(i)==0){

        di(i)=std::abs(Z.dot(X.col(i))/N0);

        zi2 = scissor_active_penalty(Omega, i, beta0, iactive);
        di(i)+=lambda2(i)*zi2;

        if(di(i)>lambda1(i)){
          active(ia)=i; iactive(i)=1; ++ia; iadd=1;
        }
      }
    }
    if(iadd==1){goto local;}


    if (keep_coefficients) BetaSTD.col(il) = beta0;
    Beta.col(il)=beta0.array();
    Beta(0,il)=Beta(0,il)-mX.dot(Beta.col(il));


    xbF=XF*Beta.col(il);
    for (i2=0; i2<NF; ++i2) {
      pF0(i2)=1.0/(1.0+exp(-xbF(i2)));
      if (pF0(i2) < threshP) {
        pF0(i2)=threshP;
      } else if (pF0(i2) > (1.0-threshP)) {
        pF0(i2)=1.0-threshP;
      }
    }
    LLF(il)=(yF.array()*pF0.log()+(1.0-yF.array())*(1.0-pF0).log()).mean();

  }

  List out = List::create(Named("LLF") = LLF.head(il), Named("nlambda") = il);
  if (keep_coefficients) {
    out["Beta"] = Beta.leftCols(il);
    out["BetaSTD"] = BetaSTD.leftCols(il);
  }
  return out;
}

static Eigen::VectorXd scissor_lambda_grid_cpp(int nlambda, double rlambda) {
  Eigen::VectorXd lambda(nlambda);
  if (nlambda == 1) {
    lambda(0) = 1.0;
    return lambda;
  }
  for (int i = 0; i < nlambda; ++i) {
    lambda(i) = std::pow(rlambda, static_cast<double>(i) / (nlambda - 1));
  }
  return lambda;
}

static Eigen::SparseMatrix<double> scissor_pad_omega_cpp(const Eigen::SparseMatrix<double>& omega) {
  typedef Eigen::Triplet<double> T;
  std::vector<T> triplets;
  triplets.reserve(omega.nonZeros());
  for (int col = 0; col < omega.outerSize(); ++col) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(omega, col); it; ++it) {
      if (it.value() != 0.0) {
        triplets.push_back(T(it.row() + 1, it.col() + 1, std::abs(it.value())));
      }
    }
  }
  Eigen::SparseMatrix<double> padded(omega.rows() + 1, omega.cols() + 1);
  padded.setFromTriplets(triplets.begin(), triplets.end());
  padded.makeCompressed();
  return padded;
}

static Eigen::MatrixXd scissor_add_intercept_cpp(const Eigen::MatrixXd& x) {
  Eigen::MatrixXd x1(x.rows(), x.cols() + 1);
  x1.col(0).setOnes();
  x1.block(0, 1, x.rows(), x.cols()) = x;
  return x1;
}

static double scissor_weighted_mean_na_cpp(const Eigen::VectorXd& x, const Eigen::VectorXd& w) {
  double num = 0.0, den = 0.0;
  for (int i = 0; i < x.size(); ++i) {
    if (!R_IsNA(x(i)) && !R_IsNaN(x(i))) {
      num += x(i) * w(i);
      den += w(i);
    }
  }
  return den > 0.0 ? num / den : NA_REAL;
}

static int scissor_count_finite_cpp(const Eigen::VectorXd& x) {
  int n = 0;
  for (int i = 0; i < x.size(); ++i) {
    if (!R_IsNA(x(i)) && !R_IsNaN(x(i))) ++n;
  }
  return n;
}

static Eigen::VectorXd scissor_cv_mean_cpp(const Eigen::MatrixXd& cv_rss,
                                           const Eigen::VectorXd& weights) {
  Eigen::VectorXd cvm(cv_rss.cols());
  for (int j = 0; j < cv_rss.cols(); ++j) {
    Eigen::VectorXd cvraw(cv_rss.rows());
    for (int i = 0; i < cv_rss.rows(); ++i) {
      cvraw(i) = (R_IsNA(cv_rss(i, j)) || R_IsNaN(cv_rss(i, j))) ?
        NA_REAL : cv_rss(i, j) / weights(i);
    }
    cvm(j) = scissor_weighted_mean_na_cpp(cvraw, weights);
  }
  return cvm;
}

static Eigen::VectorXd scissor_cv_se_cpp(const Eigen::MatrixXd& cv_rss,
                                         const Eigen::VectorXd& weights,
                                         const Eigen::VectorXd& cvm) {
  Eigen::VectorXd cvse(cv_rss.cols());
  for (int j = 0; j < cv_rss.cols(); ++j) {
    Eigen::VectorXd cvraw(cv_rss.rows());
    for (int i = 0; i < cv_rss.rows(); ++i) {
      cvraw(i) = (R_IsNA(cv_rss(i, j)) || R_IsNaN(cv_rss(i, j))) ?
        NA_REAL : cv_rss(i, j) / weights(i);
    }
    int nfoldi = scissor_count_finite_cpp(cvraw);
    if (nfoldi <= 1 || R_IsNA(cvm(j)) || R_IsNaN(cvm(j))) {
      cvse(j) = NA_REAL;
      continue;
    }
    Eigen::VectorXd sq(cvraw.size());
    for (int i = 0; i < cvraw.size(); ++i) {
      sq(i) = (R_IsNA(cvraw(i)) || R_IsNaN(cvraw(i))) ?
        NA_REAL : std::pow(cvraw(i) - cvm(j), 2.0);
    }
    cvse(j) = std::sqrt(scissor_weighted_mean_na_cpp(sq, weights) / (nfoldi - 1));
  }
  return cvse;
}

static int scissor_which_min_cpp(const Eigen::VectorXd& x, int start = 0) {
  int idx = -1;
  for (int i = start; i < x.size(); ++i) {
    if (std::isfinite(x(i)) && (idx < 0 || x(i) < x(idx))) idx = i;
  }
  if (idx < 0) stop("Scissor cross-validation has no finite loss.");
  return idx;
}

struct ScissorTrim {
  int index;
  int count;
  double loss;
};

template <typename Evaluate>
static ScissorTrim scissor_trim_choice(int index, int size, bool intercept, Evaluate evaluate) {
  std::vector<bool> visited(size, false);
  ScissorTrim best{index, 0, R_PosInf};
  while (true) {
    const int center = best.index;
    for (int j = std::max(0, center - 1); j <= std::min(size - 1, center + 1); ++j) {
      if (visited[j]) continue;
      visited[j] = true;
      const Eigen::VectorXd losses = evaluate(j);
      const int k = scissor_which_min_cpp(losses, intercept && losses.size() > 1 ? 1 : 0);
      if (losses[k] < best.loss || (losses[k] == best.loss && j < best.index))
        best = ScissorTrim{j, k + 1, losses[k]};
    }
    if (best.index == center) return best;
  }
}

static void scissor_trim_coefficients(Eigen::VectorXd& beta, const Eigen::VectorXd& rank,
                                      int count, bool intercept) {
  if (count >= beta.size()) return;
  std::vector<int> order(beta.size());
  std::iota(order.begin(), order.end(), 0);
  std::partial_sort(order.begin(), order.begin() + count, order.end(), [&](int a, int b) {
    if (intercept && (a == 0 || b == 0)) return a < b;
    const double x = std::abs(rank[a]), y = std::abs(rank[b]);
    return x == y ? a < b : x > y;
  });
  for (int i = count; i < beta.size(); ++i) beta[order[i]] = 0.0;
}

static Eigen::VectorXd scissor_fold_weights(const Nullable<IntegerVector>& foldid, int n) {
  if (foldid.isNull()) return Eigen::VectorXd();
  IntegerVector ids(foldid);
  if (ids.size() != n) stop("Invalid Scissor fold count.");
  Eigen::VectorXd weights = Eigen::VectorXd::Zero(n);
  int largest = 0;
  for (int id : ids) {
    if (id < 1 || id > n) stop("Invalid Scissor fold index.");
    ++weights(id - 1);
    largest = std::max(largest, id);
  }
  if (largest < 2 || weights.head(largest).minCoeff() == 0)
    stop("Scissor requires at least two nonempty consecutive folds.");
  weights.conservativeResize(largest);
  return weights;
}

static IntegerVector scissor_fold_rows_cpp(const IntegerVector& foldid, int fold, bool keep_equal) {
  std::vector<int> rows;
  rows.reserve(foldid.size());
  for (int i = 0; i < foldid.size(); ++i) {
    if ((foldid[i] == fold) == keep_equal) {
      rows.push_back(i);
    }
  }
  return wrap(rows);
}

static Eigen::MatrixXd scissor_subset_rows_cpp(const Eigen::MatrixXd& x, const IntegerVector& rows) {
  Eigen::MatrixXd out(rows.size(), x.cols());
  for (int i = 0; i < rows.size(); ++i) {
    out.row(i) = x.row(rows[i]);
  }
  return out;
}

static Eigen::VectorXd scissor_subset_vec_cpp(const Eigen::VectorXd& x, const IntegerVector& rows) {
  Eigen::VectorXd out(rows.size());
  for (int i = 0; i < rows.size(); ++i) {
    out(i) = x(rows[i]);
  }
  return out;
}

static Eigen::VectorXi scissor_rank_desc_abs_min_cpp(const Eigen::VectorXd& x) {
  std::vector<double> vals(x.size());
  for (int i = 0; i < x.size(); ++i) vals[i] = std::abs(x(i));
  std::vector<double> sorted = vals;
  std::sort(sorted.begin(), sorted.end(), std::greater<double>());
  sorted.erase(std::unique(sorted.begin(), sorted.end()), sorted.end());
  Eigen::VectorXi rank(x.size());
  for (int i = 0; i < x.size(); ++i) {
    rank(i) = static_cast<int>(
      std::lower_bound(sorted.begin(), sorted.end(), vals[i], std::greater<double>()) -
        sorted.begin()
    ) + 1;
  }
  return rank;
}

static NumericVector scissor_numeric_from_eigen_cpp(const Eigen::VectorXd& x) {
  NumericVector out(x.size());
  for (int i = 0; i < x.size(); ++i) out[i] = x(i);
  return out;
}

static NumericMatrix scissor_matrix_from_eigen_cpp(const Eigen::MatrixXd& x) {
  NumericMatrix out(x.rows(), x.cols());
  for (int j = 0; j < x.cols(); ++j) {
    for (int i = 0; i < x.rows(); ++i) out(i, j) = x(i, j);
  }
  return out;
}

static DataFrame scissor_log_fit_df_cpp(const Eigen::VectorXd& lambda,
                                        const Eigen::VectorXd& ll,
                                        double ll0,
                                        const Eigen::VectorXd& cvm,
                                        const Eigen::VectorXd& cvse,
                                        const Eigen::VectorXi& nzero,
                                        int index_min) {
  int n = lambda.size();
  NumericVector pdev(n), cvm_r(n), cvse_r(n);
  IntegerVector nzero_r(n);
  CharacterVector index(n);
  for (int i = 0; i < n; ++i) {
    pdev[i] = (ll0 - ll(i)) / ll0;
    cvm_r[i] = cvm(i);
    cvse_r[i] = cvse(i);
    nzero_r[i] = nzero(i);
    index[i] = (i == index_min) ? "*" : "";
  }
  return DataFrame::create(
    Named("lambda") = scissor_numeric_from_eigen_cpp(lambda),
    Named("pDev") = pdev,
    Named("cvm") = cvm_r,
    Named("cvse") = cvse_r,
    Named("nzero") = nzero_r,
    Named("index") = index,
    Named("stringsAsFactors") = false
  );
}

static DataFrame scissor_lm_fit_df_cpp(const Eigen::VectorXd& lambda,
                                       const Eigen::VectorXd& rsq,
                                       const Eigen::VectorXd& cvm,
                                       const Eigen::VectorXd& cvse,
                                       const Eigen::VectorXi& nzero,
                                       int index_min) {
  int n = lambda.size();
  NumericVector cvm_r(n), cvse_r(n);
  IntegerVector nzero_r(n);
  CharacterVector index(n);
  for (int i = 0; i < n; ++i) {
    cvm_r[i] = cvm(i);
    cvse_r[i] = cvse(i);
    nzero_r[i] = nzero(i);
    index[i] = (i == index_min) ? "*" : "";
  }
  return DataFrame::create(
    Named("lambda") = scissor_numeric_from_eigen_cpp(lambda),
    Named("rsq") = scissor_numeric_from_eigen_cpp(rsq),
    Named("cvm") = cvm_r,
    Named("cvse") = cvse_r,
    Named("nzero") = nzero_r,
    Named("index") = index,
    Named("stringsAsFactors") = false
  );
}

static Eigen::VectorXd scissor_trim_lm_cv_for_lambda_cpp(
    int il,
    const std::vector<Eigen::MatrixXd>& beta_folds,
    const std::vector<Eigen::MatrixXd>& beta_std_folds,
    const Eigen::VectorXi& nzero,
    const Eigen::MatrixXd& a0_folds,
    const Eigen::VectorXd& wbeta,
    const Eigen::MatrixXd& x,
    const Eigen::VectorXd& y,
    const IntegerVector& foldid,
    const Eigen::VectorXd& weights,
    int nfolds) {
  int p = x.cols();
  int numi = nzero(il);
  Eigen::MatrixXd beta_i(p, nfolds);
  Eigen::MatrixXd beta_std_i(p, nfolds);
  Eigen::VectorXi betao(nfolds);
  for (int f = 0; f < nfolds; ++f) {
    beta_i.col(f) = beta_folds[f].col(il);
    beta_std_i.col(f) = beta_std_folds[f].col(il);
    betao(f) = (beta_i.col(f).array() != 0.0).count();
  }

  int max_betao = betao.maxCoeff();
  int numi2 = std::min(max_betao, numi);
  int ntrim = std::max(numi2, 1);
  Eigen::MatrixXd cv_rss = Eigen::MatrixXd::Constant(nfolds, ntrim, NA_REAL);

  for (int f = 0; f < nfolds; ++f) {
    IntegerVector test_rows = scissor_fold_rows_cpp(foldid, f + 1, true);
    Eigen::MatrixXd x_test = scissor_subset_rows_cpp(x, test_rows);
    Eigen::VectorXd y_test = scissor_subset_vec_cpp(y, test_rows);
    int numj = std::min(betao(f), numi);

    if (numi2 <= 0 || numj == 0) {
      Eigen::VectorXd beta_empty(2);
      beta_empty.setZero();
      Eigen::VectorXi loc_empty(2);
      loc_empty.setZero();
      Eigen::VectorXd trim = cvTrimLmC(
        beta_empty, 0, numi2, loc_empty, x_test, y_test,
        test_rows.size(), a0_folds(f, il)
      );
      for (int k = 0; k < trim.size(); ++k) cv_rss(f, k) = trim(k);
      continue;
    }

    Eigen::VectorXd beta_j = beta_i.col(f);
    Eigen::VectorXd beta_std_rank = beta_std_i.col(f);
    double max_abs = beta_std_rank.cwiseAbs().maxCoeff();
    for (int k = 0; k < wbeta.size(); ++k) {
      if (wbeta(k) == 0.0) beta_std_rank(k) = max_abs + 1.0;
    }
    Eigen::VectorXi ranks = scissor_rank_desc_abs_min_cpp(beta_std_rank);
    std::vector<std::pair<int, int> > selected;
    for (int k = 0; k < ranks.size(); ++k) {
      if (ranks(k) <= numj) selected.push_back(std::make_pair(ranks(k), k));
    }
    std::sort(selected.begin(), selected.end());

    Eigen::VectorXd beta_sel(selected.size());
    Eigen::VectorXi loc(selected.size());
    for (int k = 0; k < static_cast<int>(selected.size()); ++k) {
      beta_sel(k) = beta_j(selected[k].second);
      loc(k) = selected[k].second;
    }
    Eigen::VectorXd trim = cvTrimLmC(
      beta_sel, numj, numi2, loc, x_test, y_test,
      test_rows.size(), a0_folds(f, il)
    );
    for (int k = 0; k < trim.size(); ++k) cv_rss(f, k) = trim(k);
  }

  return scissor_cv_mean_cpp(cv_rss, weights);
}

static Eigen::VectorXd scissor_trim_cv_for_lambda_cpp(
    int il,
    const std::vector<Eigen::MatrixXd>& beta_folds,
    const std::vector<Eigen::MatrixXd>& beta_std_folds,
    const Eigen::VectorXi& nzero,
    const Eigen::VectorXd& wbeta1,
    const Eigen::MatrixXd& x1,
    const Eigen::VectorXd& y,
    const IntegerVector& foldid,
    const Eigen::VectorXd& weights,
    int nfolds,
    double threshP) {
  int p1 = x1.cols();
  int numi = 1 + nzero(il);
  Eigen::MatrixXd beta_i(p1, nfolds);
  Eigen::MatrixXd beta_std_i(p1, nfolds);
  Eigen::VectorXi betao(nfolds);
  for (int f = 0; f < nfolds; ++f) {
    beta_i.col(f) = beta_folds[f].col(il);
    beta_std_i.col(f) = beta_std_folds[f].col(il);
    betao(f) = 1 + (beta_i.col(f).tail(p1 - 1).array() != 0.0).count();
  }
  int max_betao = betao.maxCoeff();
  int numi2 = std::max(std::min(max_betao, numi), 1);
  Eigen::MatrixXd cv_rss = Eigen::MatrixXd::Constant(nfolds, numi2, NA_REAL);
  for (int f = 0; f < nfolds; ++f) {
    IntegerVector test_rows = scissor_fold_rows_cpp(foldid, f + 1, true);
    int numj = std::min(betao(f), numi);
    Eigen::VectorXd beta_j = beta_i.col(f);
    Eigen::VectorXd beta_std_j = beta_std_i.col(f);
    Eigen::VectorXd beta_std_rank = beta_std_j;
    double max_abs = beta_std_j.cwiseAbs().maxCoeff();
    for (int k = 0; k < wbeta1.size(); ++k) {
      if (wbeta1(k) == 0.0) beta_std_rank(k) = max_abs + 1.0;
    }
    Eigen::VectorXi ranks = scissor_rank_desc_abs_min_cpp(beta_std_rank);
    std::vector<std::pair<int, int> > selected;
    for (int k = 0; k < ranks.size(); ++k) {
      if (ranks(k) <= numj) selected.push_back(std::make_pair(ranks(k), k));
    }
    std::sort(selected.begin(), selected.end());
    Eigen::VectorXd beta_sel(selected.size());
    Eigen::VectorXi loc(selected.size());
    for (int k = 0; k < static_cast<int>(selected.size()); ++k) {
      beta_sel(k) = beta_j(selected[k].second);
      loc(k) = selected[k].second;
    }
    Eigen::MatrixXd x_test = scissor_subset_rows_cpp(x1, test_rows);
    Eigen::VectorXd y_test = scissor_subset_vec_cpp(y, test_rows);
    Eigen::VectorXd trim = cvTrimLogC(beta_sel, numj, numi2, loc, x_test, y_test, test_rows.size(), threshP);
    for (int k = 0; k < trim.size(); ++k) cv_rss(f, k) = trim(k);
  }
  return scissor_cv_mean_cpp(cv_rss, weights);
}

// [[Rcpp::export]]
List scissor_gaussian_net_fit_cpp(Eigen::MatrixXd x,
                                  Eigen::VectorXd y,
                                  Eigen::SparseMatrix<double> omega,
                                  double alpha,
                                  Nullable<NumericVector> lambda = R_NilValue,
                                  int nlambda = 100,
                                  Nullable<IntegerVector> foldid = R_NilValue,
                                  bool inzero = true,
                                  bool isd = false,
                                  double thresh = 1e-7,
                                  int maxit = 100000,
                                  double threshP = 1e-5) {
  int N0 = x.rows();
  int p = x.cols();
  const Eigen::VectorXd weights = scissor_fold_weights(foldid, N0);
  if (N0 < 2 || p == 0 || y.size() != N0 || omega.rows() != p || omega.cols() != p ||
      !x.allFinite() || !y.allFinite() || !std::isfinite(alpha) || alpha < 0 || alpha > 1 ||
      !std::isfinite(thresh) || thresh <= 0 || maxit <= 0)
    stop("Invalid Gaussian Scissor inputs.");
  for (int j = 0; j < p; ++j) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(omega, j); it; ++it) {
      if (it.value() < 0 || !std::isfinite(it.value()) || (it.row() == j && it.value() != 0))
        stop("Invalid Gaussian Scissor network weights.");
    }
  }
  omega.prune(0.0);
  if (!omega.isApprox(Eigen::SparseMatrix<double>(omega.transpose())))
    stop("Gaussian Scissor requires a symmetric network.");
  Eigen::VectorXd lambdai;
  if (lambda.isNotNull()) {
    lambdai = as<Eigen::VectorXd>(NumericVector(lambda));
    if (!lambdai.size() || !lambdai.allFinite() || lambdai.minCoeff() < 0)
      stop("Invalid Gaussian Scissor lambda.");
  } else {
    if (nlambda < 1) stop("Scissor requires at least one lambda.");
    lambdai = scissor_lambda_grid_cpp(nlambda, N0 > p ? 0.0001 : 0.01);
  }
  const int nlambdai = lambdai.size();
  Eigen::VectorXi sgn1 = Eigen::VectorXi::Ones(p);
  scissor_normalize_omega(omega, sgn1);
  if (lambda.isNull()) {
    const Eigen::VectorXd centered = y.array() - y.mean();
    double top = 0;
    for (int j = 0; j < p; ++j)
      top = std::max(top, std::abs((x.col(j).array() - x.col(j).mean()).matrix().dot(centered)));
    lambdai *= top / N0 / (alpha > 0 ? alpha : 0.001);
  }
  Eigen::VectorXd rsq(nlambdai);
  Eigen::VectorXi flag = Eigen::VectorXi::Zero(nlambdai), nzero(nlambdai);
  Eigen::MatrixXd beta(p, foldid.isNull() || inzero ? nlambdai : 1);
  if (foldid.isNull()) {
    scissor_gaussian_path(x, y, omega, alpha, lambdai, thresh, maxit, beta,
                          rsq, flag, nullptr, nullptr, nullptr, -1, &nzero);
    DataFrame fit = DataFrame::create(
      Named("lambda") = scissor_numeric_from_eigen_cpp(lambdai),
      Named("rsq") = scissor_numeric_from_eigen_cpp(rsq),
      Named("nzero") = nzero,
      Named("stringsAsFactors") = false
    );
    return List::create(
      Named("Beta") = scissor_matrix_from_eigen_cpp(beta),
      Named("fit") = fit,
      Named("penalty") = "Net",
      Named("adaptive") = LogicalVector::create(false, false),
      Named("flag") = flag
    );
  }

  IntegerVector foldid_r(foldid);
  const int nfolds = weights.size();

  std::vector<Eigen::MatrixXd> beta_folds;
  if (inzero) {
    beta_folds.resize(nfolds, Eigen::MatrixXd::Zero(p, nlambdai));
  }
  Eigen::MatrixXd a0_folds = Eigen::MatrixXd::Zero(inzero ? nfolds : 0, nlambdai);
  Eigen::MatrixXd cv_rss = Eigen::MatrixXd::Constant(nfolds, nlambdai, NA_REAL);

  const std::vector<int> assignments(foldid_r.begin(), foldid_r.end());
  const double workspace = 8.0 * (x.size() + 12.0 * p + 5.0 * N0 + 3.0 * nlambdai);
  const int limit = static_cast<int>(std::min(4.0, 128.0 * 1024 * 1024 / workspace));
  const int workers = limit > 1 && p >= 64 ? omp_thread_count(limit, nfolds) : 1;
  Eigen::MatrixXi fold_flags(nlambdai, nfolds);
  std::vector<std::exception_ptr> failures(nfolds);
  Rcpp::checkUserInterrupt();
  auto fit_fold = [&](int f) {
    const int test_n = std::count(assignments.begin(), assignments.end(), f + 1);
    Eigen::MatrixXd x_train(N0 - test_n, p), x_test(test_n, p);
    Eigen::VectorXd y_train(N0 - test_n), y_test(test_n);
    for (int i = 0, train = 0, test = 0; i < N0; ++i) {
      if (assignments[i] == f + 1) {
        x_test.row(test) = x.row(i);
        y_test[test++] = y[i];
      } else {
        x_train.row(train) = x.row(i);
        y_train[train++] = y[i];
      }
    }
    Eigen::MatrixXd empty;
    Eigen::VectorXd rss(nlambdai), intercepts(nlambdai);
    Eigen::VectorXi status(nlambdai);
    scissor_gaussian_path(x_train, y_train, omega, alpha, lambdai, thresh,
                          maxit, inzero ? beta_folds[f] : empty, rss, status,
                          &x_test, &y_test, inzero ? &intercepts : nullptr,
                          -1, nullptr, workers == 1);
    fold_flags.col(f) = status;
    cv_rss.row(f) = rss.transpose();
    if (inzero) a0_folds.row(f) = intercepts.transpose();
  };
  if (workers == 1) {
    for (int f = 0; f < nfolds; ++f) fit_fold(f);
  } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers)
#endif
    for (int f = 0; f < nfolds; ++f) {
      try {
        fit_fold(f);
      } catch (...) {
        failures[f] = std::current_exception();
      }
    }
    for (const auto& error : failures) if (error) std::rethrow_exception(error);
  }
  Rcpp::checkUserInterrupt();
  flag = fold_flags.rowwise().maxCoeff();

  Eigen::VectorXd cvm = scissor_cv_mean_cpp(cv_rss, weights);
  Eigen::VectorXd cvse = scissor_cv_se_cpp(cv_rss, weights, cvm);
  int index_min = scissor_which_min_cpp(cvm);
  Eigen::MatrixXd x_original;
  Eigen::VectorXd y_original;
  if (inzero) {
    x_original = x;
    y_original = y;
  }
  Eigen::VectorXi full_flags(nlambdai);
  scissor_gaussian_path(x, y, omega, alpha, lambdai, thresh, maxit, beta,
                        rsq, full_flags, nullptr, nullptr, nullptr,
                        inzero ? -1 : index_min, &nzero);
  flag = flag.cwiseMax(full_flags);
  DataFrame fit = scissor_lm_fit_df_cpp(lambdai, rsq, cvm, cvse, nzero, index_min);

  if (!inzero) {
    Eigen::VectorXd beta_return = beta.col(0);
    return List::create(
      Named("Beta") = scissor_numeric_from_eigen_cpp(beta_return),
      Named("fit") = fit,
      Named("lambda.min") = lambdai(index_min),
      Named("penalty") = "Net",
      Named("adaptive") = LogicalVector::create(false, false),
      Named("flag") = flag
    );
  }

  const Eigen::VectorXd wbeta = Eigen::VectorXd::Ones(p);
  const auto choice = scissor_trim_choice(index_min, nlambdai, false, [&](int j) {
    return scissor_trim_lm_cv_for_lambda_cpp(
      j, beta_folds, beta_folds, nzero, a0_folds, wbeta,
      x_original, y_original, foldid_r, weights, nfolds);
  });
  const int index0 = choice.index;
  Eigen::VectorXd beta0 = beta.col(index0);
  scissor_trim_coefficients(beta0, beta0, choice.count, false);

  DataFrame fit0 = DataFrame::create(
    Named("lambda") = NumericVector::create(lambdai(index0)),
    Named("cvm") = NumericVector::create(choice.loss),
    Named("nzero") = IntegerVector::create((beta0.array() != 0.0).count()),
    Named("stringsAsFactors") = false
  );
  Eigen::VectorXd beta_return = beta.col(index_min);
  Eigen::VectorXd beta0_return = beta0;
  return List::create(
    Named("Beta") = scissor_numeric_from_eigen_cpp(beta_return),
    Named("Beta0") = scissor_numeric_from_eigen_cpp(beta0_return),
    Named("fit") = fit,
    Named("fit0") = fit0,
    Named("lambda.min") = lambdai(index_min),
    Named("lambda.opt") = lambdai(index0),
    Named("penalty") = "Net",
    Named("adaptive") = LogicalVector::create(false, false),
    Named("flag") = flag
  );
}

// [[Rcpp::export]]
List scissor_binomial_net_fit_cpp(Eigen::MatrixXd x,
                                  Eigen::VectorXd y,
                                  Eigen::SparseMatrix<double> omega,
                                  double alpha,
                                  Nullable<NumericVector> lambda = R_NilValue,
                                  int nlambda = 100,
                                  Nullable<IntegerVector> foldid = R_NilValue,
                                  bool inzero = true,
                                  bool isd = false,
                                  double thresh = 1e-7,
                                  int maxit = 100000,
                                  double threshP = 1e-5) {
  int N0 = x.rows();
  int p = x.cols();
  const Eigen::VectorXd weights = scissor_fold_weights(foldid, N0);
  if (N0 < 2 || p == 0 || y.size() != N0 || omega.rows() != p || omega.cols() != p ||
      !x.allFinite() || !y.allFinite() || !std::isfinite(alpha) || alpha < 0 || alpha > 1 ||
      !std::isfinite(thresh) || thresh <= 0 || maxit <= 0 ||
      !std::isfinite(threshP) || threshP <= 0 || threshP >= 0.5 ||
      (lambda.isNull() && nlambda < 1))
    stop("Invalid binomial Scissor inputs.");
  bool has_lambda = lambda.isNotNull();
  Eigen::VectorXd lambda_vec;
  int ilambda = 1;
  if (has_lambda) {
    NumericVector lambda_r(lambda);
    nlambda = lambda_r.size();
    lambda_vec.resize(nlambda);
    for (int i = 0; i < nlambda; ++i) lambda_vec(i) = lambda_r[i];
    if (!nlambda || !lambda_vec.allFinite() || lambda_vec.minCoeff() < 0)
      stop("Invalid binomial Scissor lambda.");
    ilambda = 0;
  } else {
    double rlambda = (N0 > p) ? 0.0001 : 0.01;
    lambda_vec = scissor_lambda_grid_cpp(nlambda, rlambda);
  }

  Eigen::SparseMatrix<double> omega1 = scissor_pad_omega_cpp(omega);
  Eigen::VectorXi sgn1 = Eigen::VectorXi::Ones(p + 1);
  scissor_normalize_omega(omega1, sgn1);

  Eigen::MatrixXd x1 = scissor_add_intercept_cpp(x);
  int p1 = p + 1;
  Eigen::ArrayXd wbeta1 = Eigen::ArrayXd::Ones(p1);
  Eigen::ArrayXd wbetai = Eigen::ArrayXd::Ones(p1);
  wbeta1(0) = 0.0;
  wbetai(0) = 0.0;
  Eigen::VectorXd wbeta1_vec = wbeta1.matrix();

  List out = NetLogC(
    x1, y, alpha, lambda_vec, nlambda, ilambda, wbeta1, wbetai,
    omega1, p1, N0, thresh, maxit, threshP
  );
  int nlambdai = as<int>(out["nlambda"]);
  if (nlambdai == 0) {
    return R_NilValue;
  }
  Eigen::MatrixXd beta = as<Eigen::MatrixXd>(out["Beta"]);
  Eigen::MatrixXd beta_std = as<Eigen::MatrixXd>(out["BetaSTD"]);
  Eigen::VectorXd lambda_all = as<Eigen::VectorXd>(out["lambda"]);
  Eigen::VectorXd lambdai = lambda_all.head(nlambdai);
  Eigen::VectorXd ll = as<Eigen::VectorXd>(out["LL"]);
  double ll0 = as<double>(out["ll0"]);
  Eigen::VectorXi flag = as<Eigen::VectorXi>(out["flag"]);
  Eigen::VectorXi nzero(nlambdai);
  for (int j = 0; j < nlambdai; ++j) nzero[j] = (beta.col(j).tail(p).array() != 0.0).count();

  if (foldid.isNull()) {
    Eigen::MatrixXd beta_return = isd ? beta_std.leftCols(nlambdai) : beta.leftCols(nlambdai);
    NumericVector pdev(nlambdai);
    IntegerVector nzero_r(nlambdai);
    for (int i = 0; i < nlambdai; ++i) {
      pdev[i] = (ll0 - ll(i)) / ll0;
      nzero_r[i] = nzero(i);
    }
    DataFrame fit = DataFrame::create(
      Named("lambda") = scissor_numeric_from_eigen_cpp(lambdai),
      Named("pDev") = pdev,
      Named("nzero") = nzero_r,
      Named("stringsAsFactors") = false
    );
    return List::create(
      Named("Beta") = scissor_matrix_from_eigen_cpp(beta_return),
      Named("fit") = fit,
      Named("penalty") = "Net",
      Named("adaptive") = LogicalVector::create(false, false),
      Named("flag") = flag
    );
  }

  IntegerVector foldid_r(foldid);
  const int nfolds = weights.size();

  std::vector<Eigen::MatrixXd> beta_folds, beta_std_folds;
  if (inzero) {
    beta_folds.assign(nfolds, Eigen::MatrixXd::Zero(p1, nlambdai));
    beta_std_folds = beta_folds;
  }
  Eigen::MatrixXd cv_rss = Eigen::MatrixXd::Constant(nfolds, nlambdai, NA_REAL);

  for (int f = 0; f < nfolds; ++f) {
    IntegerVector train_rows = scissor_fold_rows_cpp(foldid_r, f + 1, false);
    IntegerVector test_rows = scissor_fold_rows_cpp(foldid_r, f + 1, true);
    Eigen::VectorXd y_train = scissor_subset_vec_cpp(y, train_rows);
    bool has0 = false, has1 = false;
    for (int i = 0; i < y_train.size(); ++i) {
      has0 = has0 || y_train(i) == 0.0;
      has1 = has1 || y_train(i) == 1.0;
    }
    if (!has0 || !has1) continue;

    Eigen::MatrixXd x_train = scissor_subset_rows_cpp(x1, train_rows);
    Eigen::MatrixXd x_test = scissor_subset_rows_cpp(x1, test_rows);
    Eigen::VectorXd y_test = scissor_subset_vec_cpp(y, test_rows);
    Eigen::ArrayXd wbeta_fold = wbeta1;
    Eigen::ArrayXd wbetai_fold = wbetai;
    List fold_out = cvNetLogC(
      x_train, y_train, alpha, lambdai, nlambdai, wbeta_fold, wbetai_fold,
      omega1, p1, train_rows.size(), thresh, maxit,
      x_test, y_test, test_rows.size(), threshP, inzero
    );
    int fold_nlambda = as<int>(fold_out["nlambda"]);
    Eigen::VectorXd fold_llf = as<Eigen::VectorXd>(fold_out["LLF"]);
    for (int j = 0; j < fold_nlambda; ++j) {
      cv_rss(f, j) = 2.0 * (0.0 - fold_llf(j)) * test_rows.size();
    }
    if (inzero) {
      const Eigen::MatrixXd fold_beta = as<Eigen::MatrixXd>(fold_out["Beta"]);
      const Eigen::MatrixXd fold_beta_std = as<Eigen::MatrixXd>(fold_out["BetaSTD"]);
      beta_folds[f].leftCols(fold_nlambda) = fold_beta.leftCols(fold_nlambda);
      beta_std_folds[f].leftCols(fold_nlambda) = fold_beta_std.leftCols(fold_nlambda);
    }
  }

  Eigen::VectorXd cvm = scissor_cv_mean_cpp(cv_rss, weights);
  Eigen::VectorXd cvse = scissor_cv_se_cpp(cv_rss, weights, cvm);
  int index_min = scissor_which_min_cpp(cvm);
  DataFrame fit = scissor_log_fit_df_cpp(
    lambdai, ll, ll0, cvm, cvse, nzero, index_min
  );

  if (!inzero) {
    Eigen::MatrixXd beta_return = isd ? beta_std.col(index_min) : beta.col(index_min);
    return List::create(
      Named("Beta") = scissor_matrix_from_eigen_cpp(beta_return),
      Named("fit") = fit,
      Named("lambda.min") = lambdai(index_min),
      Named("penalty") = "Net",
      Named("adaptive") = LogicalVector::create(false, false),
      Named("flag") = flag
    );
  }

  const auto choice = scissor_trim_choice(index_min, nlambdai, true, [&](int j) {
    return scissor_trim_cv_for_lambda_cpp(
      j, beta_folds, beta_std_folds, nzero, wbeta1_vec, x1, y,
      foldid_r, weights, nfolds, threshP);
  });
  const int index0 = choice.index;
  Eigen::VectorXd beta0 = isd ? beta_std.col(index0) : beta.col(index0);
  scissor_trim_coefficients(beta0, beta_std.col(index0), choice.count, true);

  DataFrame fit0 = DataFrame::create(
    Named("lambda") = NumericVector::create(lambdai(index0)),
    Named("cvm") = NumericVector::create(choice.loss),
    Named("nzero") = IntegerVector::create((beta0.tail(p).array() != 0.0).count()),
    Named("stringsAsFactors") = false
  );
  Eigen::MatrixXd beta_return = isd ? beta_std.col(index_min) : beta.col(index_min);
  Eigen::VectorXd beta0_return = beta0;
  return List::create(
    Named("Beta") = scissor_matrix_from_eigen_cpp(beta_return),
    Named("Beta0") = scissor_numeric_from_eigen_cpp(beta0_return),
    Named("fit") = fit,
    Named("fit0") = fit0,
    Named("lambda.min") = lambdai(index_min),
    Named("lambda.opt") = lambdai(index0),
    Named("penalty") = "Net",
    Named("adaptive") = LogicalVector::create(false, false),
    Named("flag") = flag
  );
}
