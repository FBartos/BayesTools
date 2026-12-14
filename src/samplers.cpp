// Model-local sampling declarations. Only a graph containing a plan
// observation can activate this factory. The observation has unit mass.
#include <distribution/VectorDist.h>
#include <graph/Graph.h>
#include <graph/StochasticNode.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>
#include <sampler/SamplerFactory.h>
#include <module/Module.h>
#include <rng/RNG.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <map>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>
#include "gaussian_joint.h"
#include "orbit.h"

namespace bt {
using Vec=std::vector<double>;
using Lengths=std::vector<unsigned long>;
using Params=std::vector<const double*>;
using jags::StochasticNode;
using jags::GraphView;
using jags::RNG;
constexpr double inf=std::numeric_limits<double>::infinity();

enum Method { Gated=1, Factor, Corrected, Block, GatedBlock, Screen, Readout, Gaussian,
              Bias, Location, Cluster, Scale, Orbit };
enum Role { Intercept=1, Coefficient, Spread, Parameter, Indicator, Branch, Slope, Weight, Innovation };
static const char* names[] = {"","GatedSlice","FactorSlice","CorrectedSlice","CorrectedBlock",
  "GatedCorrectedBlock","ScreenedFinite","FiniteReadout","GaussianJoint","IndependentBiasJoint",
  "LocationBlock","JointCluster","LocationScale","R2Orbit"};

struct Marker final : jags::VectorDist {
  bool domain;
  explicit Marker(bool specialized):VectorDist(specialized?"drmplan":"dbtplan",8),domain(specialized) {}
  bool isSupportFixed(std::vector<bool> const&) const override {return true;}
  bool checkParameterLength(const Lengths& len) const override {
    return len.size()==8 && len[0]>0 && len[1]==1 && len[2]>0 && len[3]==18 &&
           len[4]>0 && len[6]>0 && len[4]==len[7] && len[5]%len[4]==0;
  }
  bool checkParameterValue(const Params& p,const Lengths&) const override {
    auto x=p[3];
    for(int i=0;i<18;++i) if(!std::isfinite(x[i])) return false;
    for(int i:{0,1,2,8,10,12,17}) if(x[i]!=std::floor(x[i]) || x[i]>1e7 || x[i]<0) return false;
    return x[0]>0 && x[1]>=Gated && x[1]<=Orbit && x[2]>0 && x[8]>=3 &&
           x[10]>=Intercept && x[10]<=Innovation && x[11]>0 && x[17]>0;
  }
  unsigned long length(const Lengths&) const override {return 1;}
  double logDensity(const double* x,jags::PDFType,const Params&,const Lengths&) const override {
    return x[0]==1 ? 0. : -inf;
  }
  void randomSample(double* x,const Params&,const Lengths&,RNG*) const override {x[0]=1;}
  void support(double* l,double* u,const Params&,const Lengths&) const override {*l=1;*u=1;}
};

struct Entry {
  StochasticNode *node,*tag;
  int start=0;
  const double* control() const {return tag->parents()[3]->value(0);}
  int id() const {return int(control()[2]);}
  int role() const {return int(control()[10]);}
  int levels() const {return int(control()[12]);}
  bool active(double value) const {
    auto levels=tag->parents()[2];
    auto p=levels->value(0);
    return p[0]==-1 || std::find(p,p+levels->length(),value)!=p+levels->length();
  }
  bool active(unsigned int chain) const {return active(*tag->parents()[1]->value(chain));}
};

// Only the sampler that owns this record writes to it. History is collected
// separately from restorable caches and never participates in proposals.
struct Record {
  int id,method,chain,dimension;
  int warm=0, warmAccepted=0, proposed=0, accepted=0, redraws=0, exact=0;
  bool fallback=false;
  int levels=0;
  Vec probability;
  Record(const Entry& e,int m,int c,int d):id(e.id()),method(m),chain(c+1),dimension(d) {}
};
using RecordPtr=std::shared_ptr<Record>;
static thread_local std::vector<RecordPtr> records;
static thread_local bool capture=false;

// The domain module can consult this thread-local request through the
// registered C ABI. An exact evaluation always sees a null request.
struct Grid {double mean,variance,log_weight; int max_rules;};
struct Surrogate {
  double fields[5];
  explicit Surrogate(Grid g): fields{g.mean,g.variance,g.log_weight,double(g.max_rules),0.} {}
};
static thread_local Surrogate* surrogate=nullptr;
extern "C" double* bt_current_proposal() {
  return surrogate?surrogate->fields:nullptr;
}

struct ProposalScope {
  Surrogate *previous;
  explicit ProposalScope(Surrogate* next):previous(surrogate){surrogate=next;}
  ~ProposalScope(){surrogate=previous;}
};

struct Kernel final : jags::Sampler {
  GraphView* view;
  std::vector<Entry> entries;
  int method, dimension;
  bool adapt=true, corrected;
  double threshold;
  Grid grid;
  std::vector<RecordPtr> reports;
  std::vector<Vec> widths;
  std::vector<int> steps;
  std::vector<GaussianJointWorkspace> workspaces;
  std::vector<std::unique_ptr<GraphView>> local;

  Kernel(GraphView* graph,std::vector<Entry> fields,const jags::Graph& model):Sampler(graph),view(graph),entries(std::move(fields)) {
    const double* settings=entries[0].control();
    method=int(settings[1]); adapt=method!=Readout && method!=Gaussian; corrected=settings[3]!=0;
    threshold=settings[4];
    grid={settings[5],settings[6],settings[7],int(settings[8])};
    dimension=0;
    Vec width;
    for(auto& e:entries) {
      e.start=dimension;
      if(method!=Gaussian && e.role()==Innovation) {
        local.emplace_back(new GraphView(std::vector<StochasticNode*>{e.node},model));
      } else local.emplace_back();
      for(unsigned long k=0;k<e.node->length();++k) width.push_back(e.control()[11]);
      dimension+=int(e.node->length());
    }
    for(unsigned int c=0;c<jags::nchain(view);++c) {
      widths.push_back(width);
      if(method==Gaussian || method==Location || method==Cluster || method==Bias) workspaces.emplace_back();
      steps.push_back(0);
      int directions=0;
      for(auto const& e:entries) directions+=std::max(1,int(e.node->length())-1);
      auto record=std::make_shared<Record>(entries[0],method,c,directions);
      reports.push_back(record);
      if(capture) records.push_back(record);
    }
  }
  std::string name() const override {
    auto* marker=static_cast<const Marker*>(entries[0].tag->distribution());
    return std::string(marker->domain?"RoBMA::":"BayesTools::")+names[method];
  }
  bool isAdaptive() const override {return method!=Gaussian && method!=Readout;}
  void adaptOff() override {adapt=false;}
  bool checkAdaptation() const override {return true;}

  // Restricted line slice with randomized finite stepping-out and
  // shrinkage. Bracketing expands a uniformly split number of times.
  void line(Vec& x,const Vec& direction,const Vec& lower,const Vec& upper,
            unsigned int chain,RNG& rng,const std::function<double()>& collapsed={},
            const GraphView* single=nullptr,int focal=0) {
    double left=-inf,right=inf;
    for(int j=0;j<dimension;++j) if(direction[j]!=0) {
      double a=(lower[j]-x[j])/direction[j], b=(upper[j]-x[j])/direction[j];
      left=std::max(left,std::min(a,b)); right=std::min(right,std::max(a,b));
    }
    if(left>0 || right<0 || !(right>left)) throw std::runtime_error("Invalid line support");
    Vec y=x;
    auto density=[&](double t) {
      if(t<=left || t>=right) return -inf;
      for(int j=0;j<dimension;++j) if(direction[j]!=0) {
        y[j]=x[j]+t*direction[j];
        if(!(y[j]>lower[j] && y[j]<upper[j])) return -inf;
      }
      if(single) {
        single->setValue(&y[focal],1,chain);
        return single->logFullConditional(chain);
      }
      view->setValue(y,chain);
      return collapsed?collapsed():view->logFullConditional(chain);
    };
    double current=collapsed?collapsed():(single?single:view)->logFullConditional(chain);
    if(!std::isfinite(current)) throw std::runtime_error("Nonfinite initial full conditional");
    double height=current-rng.exponential();
    double l=-rng.uniform(), r=l+1;
    int a=int(32*rng.uniform()), b=31-a;
    while(a-->0 && l>left && density(l)>height) --l;
    while(b-->0 && r<right && density(r)>height) ++r;
    l=std::max(left,l); r=std::min(right,r);
    for(int i=0;i<1024;++i) {
      double t=l+(r-l)*rng.uniform();
      if(density(t)>=height) {x.swap(y);return;}
      if(t<0) l=t; else r=t;
    }
    throw std::runtime_error("Line slice could not resolve the conditional support");
  }

  void gaussian(Vec& x,unsigned int chain,RNG& rng) {
    auto& workspace=workspaces.at(chain);
    auto& parents=entries.front().tag->parents();
    const int p=int(parents[5]->length()/parents[4]->length());
    if(p<1 || p>int(entries.size()) || dimension!=int(entries.size()))
      throw std::runtime_error("Invalid Gaussian coefficient layout");
    int m=0;
    for(int j=0;j<p;++j) {
      auto a=entries[j].control();
      if(a[16]<0 || a[16]>dimension-p || a[16]!=std::floor(a[16]))
        throw std::runtime_error("Invalid Gaussian indicator layout");
      m=std::max(m,int(a[16]));
    }
    std::vector<int> group(p),gates(m);
    Vec mean(p),sd(p),prob(m);
    for(int j=0;j<p;++j) {
      auto a=entries[j].control();
      mean[j]=a[14]; sd[j]=a[15]; group[j]=int(a[16]);
      if(group[j]<0 || group[j]>m || !(sd[j]>0)) throw std::runtime_error("Invalid Gaussian group");
    }
    for(int j=0;j<m;++j) {
      prob[j]=entries[j+p].control()[16]; gates[j]=int(x[j+p]);
    }
    if(parents[5]->length()!=parents[4]->length()*p) throw std::runtime_error("Invalid Gaussian design");
    GaussianJointData data{parents[4]->length(),std::size_t(p),std::size_t(m),parents[4]->value(chain),
      parents[5]->value(chain),parents[6]->value(chain),parents[7]->value(chain),
      mean.data(),sd.data(),group.data()};
    int last=dimension;
    while(last>p+m && entries[last-1].role()==Innovation) --last;
    const bool clustered=last<dimension;
    if(parents[6]->length()!=data.n*(clustered?3:1))
      throw std::runtime_error("Mismatched Gaussian cluster declaration");
    const double* loading=data.precision+data.n;
    if(clustered) workspace.clusters.initialize(loading+data.n,data.n,dimension-last);
    auto marginal=[&]() {
      return clustered?workspace.clusters.integrate(data,loading):data;
    };
    // Integrate all location coefficients while sampling the SD and
    // its optional inclusion gate. Re-draw them immediately afterwards.
    // The JAGS deterministic graph recomputes precision and offset at
    // each candidate. No current coefficient enters this likelihood.
    for(int j=p+m;j<last;++j) {
      auto& e=entries[j];
      auto collapsed=[&]() {
        return gaussian_collapsed(marginal(),gates.data(),workspace)+e.node->logDensity(chain,jags::PDF_FULL);
      };
      if(e.role()==Indicator) {
        x[j]=0; view->setValue(x,chain);
        double off=collapsed();
        x[j]=1; view->setValue(x,chain);
        double on=collapsed();
        if(!std::isfinite(off-on)) throw std::runtime_error("Unresolved Gaussian scale odds");
        if(rng.uniform()>=1./(1.+std::exp(off-on))) {x[j]=0;view->setValue(x,chain);}
      } else if(e.role()==Spread) {
        if(!e.active(chain)) {
          e.node->randomSample(&rng,chain);
          x[j]=e.node->value(chain)[0]; view->setValue(x,chain);
        } else {
          Vec d(dimension),lo(dimension),hi(dimension);
          e.node->support(&lo[j],&hi[j],1,chain);
          d[j]=widths[chain][j];
          line(x,d,lo,hi,chain,rng,collapsed);
        }
      } else throw std::runtime_error("Unexpected Gaussian scale coordinate");
    }
    gaussian_joint_update(marginal(),prob.data(),gates.data(),x.data(),rng,workspace);
    if(clustered) workspace.clusters.restore(data,loading,gates.data(),x.data(),x.data()+last,rng);
    for(int j=0;j<m;++j) x[j+p]=gates[j];
    view->setValue(x,chain);
  }

  // At a branch switch translate the active intercept to keep the
  // average bias-adjusted predictor constant. The change of variables
  // has unit Jacobian. Sample in this coordinate by exact enumeration.
  void finite(Vec& x,const Entry& indicator,unsigned int chain,RNG& rng,Record& report) {
    int first=indicator.role()==Branch?1:0;
    int k=indicator.levels(), j=indicator.start;
    const Entry* intercept=nullptr;
    auto shift=[&](double branch) {
      double result=0;
      for(auto const& e:entries) if(e.role()==Slope && e.active(branch)) result+=x[e.start]*e.control()[13];
      return result;
    };
    if(first==1 && method!=Readout) {
      for(auto const& e:entries) if(e.role()==Intercept && e.active(chain) && !jags::isBounded(e.node) &&
          e.node->distribution()->name()=="dnorm") intercept=&e;
    }
    double center=intercept?x[intercept->start]+shift(x[j]):0;
    // A gate transports its entire slab at fixed standardized noise.
    // The offset excludes the current term. The remaining predictor
    // and precision are therefore the same on both sides of the move.
    struct Transport {int i;double closed,open;};
    std::vector<Transport> moves;
    double jacobian=0;
    if(!first && indicator.control()[16]<0 && rng.uniform()<.8) {
      auto& parents=indicator.tag->parents();
      int n=int(parents[4]->length()), p=int(parents[5]->length())/n;
      std::vector<int> index(p,-1), group(p,0);
      Vec mean(p),sd(p),offset(parents[7]->value(chain),parents[7]->value(chain)+n);
      const auto* X=parents[5]->value(chain);
      for(const auto& e:entries) {
        auto cfg=e.control();
        if(cfg[16]<=0 || e.tag->parents()[1]!=indicator.node) continue;
        int k=int(cfg[16])-1;
        if(k<0 || k>=p || index[k]!=-1 || !(cfg[15]>0)) throw std::runtime_error("Invalid slab coordinate");
        index[k]=e.start; mean[k]=cfg[14]; sd[k]=cfg[15];
        if(x[j]==1) for(int h=0;h<n;++h) offset[h]-=X[h+k*n]*x[e.start];
      }
      if(std::find(index.begin(),index.end(),-1)!=index.end()) throw std::runtime_error("Missing slab coordinate");
      GaussianJointData data{std::size_t(n),std::size_t(p),0,parents[4]->value(chain),X,
        parents[6]->value(chain),offset.data(),mean.data(),sd.data(),group.data()};
      auto& w=workspaces.at(chain);
      std::vector<int> innovations;
      const double* loading=data.precision+n;
      if(indicator.control()[16]==-3) {
        for(const auto& e:entries) if(e.role()==Innovation) innovations.push_back(e.start);
        w.clusters.initialize(loading+n,n,innovations.size());
        for(int i=0;i<n;++i) offset[i]-=loading[i]*x[innovations[w.clusters.owner[i]]];
        data=w.clusters.integrate(data,loading);
      }
      if(indicator.control()[16]==-2)
        w.whiten.apply(data,parents[6]->value(chain),parents[6]->length());
      gaussian_detail::prepare(data,w);
      gaussian_detail::condition(data,w,w.current);
      auto& fit=w.current;
      Vec z(p);
      if(x[j]==0) {
        for(int k=0;k<p;++k) z[k]=(x[index[k]]-mean[k])/sd[k];
        gaussian_detail::solve_transpose(fit,z);
        for(int k=0;k<p;++k) moves.push_back({index[k],x[index[k]],mean[k]+w.scale[k]*(fit.mode[k]+z[k])});
      } else {
        for(int k=0;k<p;++k) z[k]=(x[index[k]]-mean[k])/w.scale[k]-fit.mode[k];
        for(int k=0;k<p;++k) {
          double prior=0;
          for(int h=k;h<p;++h) prior+=fit.lower[h*p+k]*z[h];
          moves.push_back({index[k],mean[k]+sd[k]*prior,x[index[k]]});
        }
      }
      for(int k=0;k<p;++k) jacobian-=w.log_scale[k]+std::log(fit.lower[k*p+k]);
      // Keep the conditional standard-normal residual of each cluster
      // innovation fixed. Only the conditional mean moves, with unit
      // Jacobian. The selection normalizer remains in the exact score.
      if(!innovations.empty()) {
        Vec shift(innovations.size());
        const double* precision=parents[6]->value(chain);
        for(int i=0;i<n;++i) {
          double delta=0;
          for(int k=0;k<p;++k) delta+=X[i+k*n]*moves[k].open;
          shift[w.clusters.owner[i]]-=loading[i]*precision[i]*delta;
        }
        for(std::size_t k=0;k<innovations.size();++k) {
          const int id=innovations[k];
          double change=shift[k]/w.clusters.information[k];
          moves.push_back({id,x[id]-x[j]*change,x[id]+(1-x[j])*change});
        }
      }
    }
    auto set=[&](int state) {
      x[j]=state;
      if(intercept) x[intercept->start]=center-shift(x[j]);
      for(auto& move:moves) x[move.i]=state?move.open:move.closed;
      view->setValue(x,chain);
    };
    Vec lp(k);
    for(int i=0;i<k;++i) {
      set(first+i);
      lp[i]=view->logFullConditional(chain)+(i==1?jacobian:0.);
    }
    const double hi=*std::max_element(lp.begin(),lp.end());
    if(!std::isfinite(hi)) throw std::runtime_error("No admissible state in finite sampler");
    double mass=0;
    for(double& v:lp) {v=std::exp(v-hi);mass+=v;}
    if(!(mass>0)) throw std::runtime_error("Invalid finite sampler probabilities");
    if(method==Readout && !adapt) {
      report.levels=k;
      for(double p:lp) report.probability.push_back(p/mass);
    }
    double u=rng.uniform()*mass;
    int selected=0;
    while(selected<k-1 && u>=lp[selected]) u-=lp[selected++];
    set(first+selected);
  }

  // A sequence of reversible updates is reversible when its order and
  // reverse are equiprobable. The entire sweep then needs one correction.
  void sweep(Vec& x,unsigned int chain,RNG& rng,Record& report) {
    Vec lo(dimension),hi(dimension),d(dimension);
    std::vector<int> order(entries.size());
    std::iota(order.begin(),order.end(),0);
    if(rng.uniform()<.5) std::reverse(order.begin(),order.end());
    bool together=method==Block || method==GatedBlock || method==Factor;
    bool directional=together && entries.size()>1;
    bool simplex=false, sparse=false;
    for(auto const& e:entries) {
      if(e.levels()) continue;
      e.node->support(lo.data()+e.start,hi.data()+e.start,e.node->length(),chain);
      if(e.node->length()>1) {
        simplex=true;
        const auto* shape=e.node->parents().front();
        if(shape->isFixed() && shape->length()==e.node->length()) {
          auto alpha=shape->value(chain);
          sparse|=(*std::min_element(alpha,alpha+shape->length())<.5);
        }
      }
    }
    // A very small simplex spacing limits a common line even in a
    // direction intended to move a different parameter. Alternate
    // joint and separate kernels with state-independent probabilities.
    if(directional && simplex) directional=rng.uniform()<(sparse?.1:.4);
    if(directional) {
      int n=0;
      for(auto const& e:entries) if(e.active(chain)) n+=std::max(1,int(e.node->length())-1);
      // A random orthogonal frame keeps full support in the block and
      // does not depend on any current coordinate along the line.
      std::vector<Vec> frame;
      for(int i=0;i<n;++i) {
        Vec v(dimension);
        for(auto const& e:entries) if(e.active(chain)) {
          // A simplex contributes d-1 directions, orthogonal to the
          // vector of ones. Use the same scalar width within one simplex.
          int size=int(e.node->length());
          if(size==1) {v[e.start]=rng.normal();continue;}
          for(int k=1;k<size;++k) {
            double q=rng.normal()/std::sqrt(double(k)*(k+1));
            for(int j=0;j<k;++j) v[e.start+j]+=q;
            v[e.start+k]-=k*q;
          }
        }
        for(auto const& q:frame) {
          double dot=std::inner_product(q.begin(),q.end(),v.begin(),0.);
          for(int j=0;j<dimension;++j) v[j]-=dot*q[j];
        }
        double norm=std::sqrt(std::inner_product(v.begin(),v.end(),v.begin(),0.));
        if(!(norm>0)) throw std::runtime_error("Singular block direction");
        for(double& value:v) value/=norm;
        frame.push_back(v);
      }
      if(rng.uniform()<.5) std::reverse(frame.begin(),frame.end());
      for(auto const& axis:frame) {
        for(auto const& e:entries) {
          int j=e.start, size=int(e.node->length());
          double w=widths[chain][j];
          if(size==1) {d[j]=w*axis[j];continue;}
          double sum=0;
          for(int k=0;k<size-1;++k) {d[j+k]=w*axis[j+k];sum+=d[j+k];}
          d[j+size-1]=-sum;
        }
        line(x,d,lo,hi,chain,rng);
      }
    }
    for(int i:order) {
      auto const& e=entries[i];
      int j=e.start, size=int(e.node->length());
      if(e.levels()) {finite(x,e,chain,rng,report);continue;}
      if(!e.active(chain)) {
        // A custom BayesTools likelihood may refer directly to an
        // inactive primitive. Protect that case by the likelihood ratio.
        const bool domain=static_cast<const Marker*>(e.tag->distribution())->domain;
        double start=domain ? 0. : view->logLikelihood(chain);
        e.node->randomSample(&rng,chain);
        Vec next=x;
        std::copy_n(e.node->value(chain),size,next.begin()+j);
        view->setValue(next,chain);
        if(domain || std::log(rng.uniform())<view->logLikelihood(chain)-start) x.swap(next);
        else view->setValue(x,chain);
        ++report.redraws;
        continue;
      }
      if(directional) continue;
      if(size>1 && sparse && rng.uniform()<.5) {
        // Independence proposal from this simplex prior. The other
        // sampled coordinates are fixed, so only its children contribute.
        double start=view->logLikelihood(chain);
        e.node->randomSample(&rng,chain);
        Vec next=x;
        std::copy_n(e.node->value(chain),size,next.begin()+j);
        view->setValue(next,chain);
        double change=view->logLikelihood(chain)-start;
        if(std::isnan(change)) throw std::runtime_error("Undefined simplex proposal ratio");
        if(std::log(rng.uniform())<change) x.swap(next); else view->setValue(x,chain);
        continue;
      }
      if(size==1) {
        std::fill(d.begin(),d.end(),0.);
        d[j]=widths[chain][j];
        line(x,d,lo,hi,chain,rng,{},local[i].get(),j);
      } else {
        // A random pivot and random scan of pairwise simplex contrasts
        // avoids a distinguished cell. Every move conserves total mass.
        int pivot=int(rng.uniform()*size);
        bool forward=rng.uniform()<.5;
        for(int h=1;h<size;++h) {
          int k=(pivot+(forward?h:size-h))%size;
          std::fill(d.begin(),d.end(),0.);
          d[j+pivot]=widths[chain][j+pivot]; d[j+k]=-d[j+pivot];
          line(x,d,lo,hi,chain,rng);
        }
      }
    }
  }

  void rescale(Vec& x,unsigned int chain,RNG& rng) {
    // tau -> a*tau and z -> z/a leave the physical random effects
    // unchanged. The log-Jacobian for m innovations is (1-m)*log(a).
    if(!(x[0]>0)) return;
    double t=.4*rng.normal()/std::sqrt(double(dimension));
    Vec y=x; y[0]*=std::exp(t);
    double l,u; entries[0].node->support(&l,&u,1,chain);
    if(!(y[0]>l && y[0]<u)) return;
    int innovations=0;
    for(const auto& e:entries) if(e.role()==Innovation) {
      y[e.start]*=std::exp(-t);
      ++innovations;
    }
    double lp=view->logFullConditional(chain);
    view->setValue(y,chain);
    double ratio=view->logFullConditional(chain)-lp+(1.-innovations)*t;
    if(std::isnan(ratio)) throw std::runtime_error("Invalid random-scale move");
    if(std::log(rng.uniform())<ratio) x.swap(y); else view->setValue(x,chain);
  }

  void orbit(Vec& x,unsigned int chain,RNG& rng,Record& report) {
    std::vector<int> open;
    Vec alpha;
    for(int j=1;j<dimension;++j) {
      double flag=entries[j].tag->parents()[1]->value(chain)[0];
      if(flag!=0. && flag!=1.) throw std::runtime_error("Invalid budget gate");
      open.push_back(int(flag));
      alpha.push_back(entries[j].control()[14]);
    }
    Vec proposal=x;
    auto shape=entries.front().control();
    if(!orbit_proposal(proposal,open,shape[14],shape[15],alpha,rng)) return;
    double initial=view->logLikelihood(chain);
    view->setValue(proposal,chain);
    double change=view->logLikelihood(chain)-initial;
    if(std::isnan(change)) throw std::runtime_error("Invalid budget likelihood ratio");
    bool keep=std::log(rng.uniform())<change;
    if(keep) x.swap(proposal); else view->setValue(x,chain);
    if(!adapt) {++report.proposed;report.accepted+=keep;}
  }

  void update(unsigned int chain,RNG* rng) override {
    Vec x(dimension);
    view->getValue(x,chain);
    auto& report=*reports[chain];
    if(method==Gaussian) {gaussian(x,chain,*rng);return;}
    Vec before=x;
    bool screen=corrected && !report.fallback;
    // A dormant block is a pure prior refresh, independent of the
    // likelihood. No surrogate evaluation or correction is necessary.
    if(screen && entries.front().tag->parents()[2]->value(0)[0]!=-1 &&
       std::all_of(entries.begin(),entries.end(),[&](const Entry& e){return !e.active(chain);})) screen=false;
    double start=screen?view->logFullConditional(chain):0;
    double coarseStart=0,coarseEnd=0;
    Surrogate trial{grid};
    {
      ProposalScope scope(screen?&trial:nullptr);
      if(screen) coarseStart=view->logFullConditional(chain);
      double entering=trial.fields[4];
      sweep(x,chain,*rng,report);
      // The correction concerns the endpoints only. Evaluating a third
      // level during enumeration is not evidence about this proposal.
      trial.fields[4]=entering;
      if(screen) coarseEnd=view->logFullConditional(chain);
    }
    if(trial.fields[4]!=0. && (method!=Screen || x!=before)) {
      double change=(view->logFullConditional(chain)-start)-(coarseEnd-coarseStart);
      if(std::isnan(change)) throw std::runtime_error("Invalid selection correction ratio");
      bool keep=std::log(rng->uniform())<change;
      if(!keep) {view->setValue(before,chain);x=before;}
      if(adapt) {++report.warm;report.warmAccepted+=keep;}
      else {++report.proposed;report.accepted+=keep;}
    } else ++report.exact;
    if(method==Scale) rescale(x,chain,*rng);
    if(method==Orbit) orbit(x,chain,*rng,report);
    if(adapt) {
      int iteration=++steps[chain];
      // Adapt only from completed, accepted-or-restored transitions.
      if(iteration<=5000) for(int j=0;j<dimension;++j) {
        double& w=widths[chain][j];
        double target=std::abs(x[j]-before[j])*3;
        if(target>0 && std::isfinite(target)) w+=(target-w)/std::min(100,iteration+5);
      }
      if(report.warm==50 && std::pow(double(report.warmAccepted)/50,1./report.dimension)<threshold) {
        report.fallback=true;
      }
    }
  }
};

struct Factory final : jags::SamplerFactory {
  std::string name() const override {return "BayesTools::Declarations";}
  std::vector<jags::Sampler*> makeSamplers(std::list<StochasticNode*> const& nodes,
                                          jags::Graph const& graph) const override {
    std::map<int,std::vector<Entry>> groups;
    for(auto* node:nodes) {
      for(auto* child:*node->stochasticChildren()) {
        if(!graph.contains(child) || !dynamic_cast<Marker const*>(child->distribution()) ||
           child->parents()[0]!=node || !jags::isObserved(child)) continue;
        auto& p=child->parents();
        if(!p[2]->isFixed() || !p[3]->isFixed()) throw std::runtime_error("Sampling declarations must be fixed");
        Entry entry{node,child};
        auto settings=entry.control();
        if(settings[16]==-3 && 3*p[4]->length()!=p[6]->length())
          throw std::runtime_error("Mismatched Gaussian cluster loadings");
        if(settings[16]!=-2 && settings[16]!=-3 && p[4]->length()!=p[6]->length() &&
           !(settings[1]==Gaussian && 3*p[4]->length()==p[6]->length()))
          throw std::runtime_error("Mismatched Gaussian observation precisions");
        if(settings[16]<0 && (settings[12]!=2 || (settings[1]!=Location && settings[1]!=Cluster && settings[1]!=Bias)))
          throw std::runtime_error("Unsupported Gaussian gate working chart");
        if(settings[1]==Orbit && node->length()!=1) {
          throw std::runtime_error("A variance budget requires scalar coordinates");
        }
        if((int(settings[12])>0) != node->isDiscreteValued() ||
           (node->length()>1 && node->distribution()->name()!="ddirch")) {
          throw std::runtime_error("The declared sampling coordinate has the wrong support");
        }
        groups[int(settings[0])].push_back(entry);
      }
    }
    std::vector<jags::Sampler*> out;
    try {
      for(auto& pair:groups) {
        auto& group=pair.second;
        if(group.size()!=std::size_t(group[0].control()[17])) {
          throw std::runtime_error("Incomplete sampler declaration for group "+std::to_string(pair.first));
        }
        for(auto const& e:group) if(e.control()[1]!=group.front().control()[1] ||
             e.control()[17]!=group.front().control()[17]) {
          throw std::runtime_error("Inconsistent block membership");
        }
        std::sort(group.begin(),group.end(),[](auto const& a,auto const& b){return a.id()<b.id();});
        std::vector<StochasticNode*> block;
        for(auto& e:group) block.push_back(e.node);
        auto* graphView=new GraphView(block,graph);
        out.push_back(new Kernel(graphView,group,graph));
      }
    } catch(...) {
      for(auto* sampler:out) delete sampler;
      throw;
    }
    return out;
  }
};

class SamplerModule final : public jags::Module {
public:
  SamplerModule(): jags::Module("BayesTools") {
    insert(new Marker(false));
    insert(new Marker(true));
    insert(new Factory);
  }
  ~SamplerModule() override {
    unload();
    for(auto factory:samplerFactories()) delete factory;
    for(auto distribution:distributions()) delete distribution;
  }
};
static SamplerModule module;
} // namespace bt

#define R_NO_REMAP
#include <Rinternals.h>

extern "C" SEXP bt_sampler_report(SEXP reset) {
  if(reset==R_NilValue) {bt::records.clear();bt::capture=false;return R_NilValue;}
  if(TYPEOF(reset)!=LGLSXP || XLENGTH(reset)!=1 || LOGICAL(reset)[0]==NA_LOGICAL)
    Rf_error("Invalid sampler report request");
  if(LOGICAL(reset)[0]) {bt::records.clear();bt::capture=true;return R_NilValue;}
  SEXP result=PROTECT(Rf_allocVector(VECSXP,bt::records.size()));
  for(std::size_t k=0;k<bt::records.size();++k) {
    auto& s=*bt::records[k];
    SEXP entry=PROTECT(Rf_allocVector(VECSXP,3));
    SEXP meta=PROTECT(Rf_allocVector(REALSXP,11));
    double fields[]={double(s.id),double(s.chain),double(s.dimension),double(s.warm),
      double(s.warmAccepted),double(s.proposed),double(s.accepted),double(s.fallback),
      double(s.redraws),double(s.exact),double(s.levels)};
    std::copy_n(fields,11,REAL(meta));
    SET_VECTOR_ELT(entry,0,meta);
    SET_VECTOR_ELT(entry,1,Rf_mkString(bt::names[s.method]));
    if(s.levels) {
      SEXP trace=PROTECT(Rf_allocMatrix(REALSXP,s.levels,s.probability.size()/s.levels));
      std::copy(s.probability.begin(),s.probability.end(),REAL(trace));
      SET_VECTOR_ELT(entry,2,trace);
      UNPROTECT(1);
    }
    SET_VECTOR_ELT(result,k,entry);
    UNPROTECT(2);
  }
  bt::records.clear();bt::capture=false;
  UNPROTECT(1);
  return result;
}
