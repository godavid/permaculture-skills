// A strip of stores of equal arc length. The surface grid only gives the contact
// length and the available water. The lower half of the strip's cross-section only
// stores; the upper half also exchanges water with the neighboring sections.
class StripTransfer {
    struct Part {
        double fraction, velocity, deviation, outer;
        double enter, upper, middle, breakpoint;
        double transfer(double h) const {
            return h<=breakpoint ? middle*h : middle*breakpoint+upper*(h-breakpoint);
        }
    };
    struct Node {
        int first, end;                // Contacts [first, end) that share one water level
        double length, stored, volume, enter, mobile_water;
        bool is_side;
        double multiplier, dz, ridge, smoothing2;    // The right-hand edge
        double begins, h, q, right_side, increment, base;
        double a, b, branch;
    };
    struct Exchange { int c; double change_delta; };
    std::vector<Exchange> exchange;
    const std::vector<Strip>& row_line;
    const double breadth, half, cell_area;
    std::vector<Part> part;
    std::vector<Node> p;
    std::vector<int> ends;
    std::vector<int> storage;
    std::vector<uint8_t> active;
    double helper=0.;
    double* cross_section;

    // Signed volume over the time step divided by the strip width.
    // a = dq/dh_left and b = -dq/dh_right, both non-negative.
    double edge(int i, double dt, double& a, double& b) const {
        const Node &u=p[i], &v=p[i+1];
        const double d=u.dz+(u.h-v.h);
        const bool left_side=d>=0;
        double head_depth=half+(left_side ? u.h : v.h-u.dz)-u.ridge;
        a=b=0.;
        if (head_depth<=0.) return 0.;
        const bool fills=head_depth<=half;
        head_depth=min(head_depth,half);
        const double ratio=breadth/(breadth+2*head_depth);
        const double rh=head_depth*ratio;
        // The slope is smoothed; the smoothing level difference scales with the edge distance.
        const double t=d*d+u.smoothing2;
        const double k=dt*u.multiplier*head_depth*std::cbrt(rh*rh)/std::sqrt(std::sqrt(t));
        const double q=k*d;
        a=b=k*(1.-.5*d*d/t);
        if (fills) (left_side ? a : b)+=std::abs(q)/head_depth*(1.+(2./3.)*ratio);
        return q;
    }

    // h is the water level relative to the top rim of the strip. Below it the slot,
    // above it the exchange with the surface, changes the balance.
    double store_fn(const Node& x, double h) const {
        if (h<=0.) return x.length*h;
        double d=0.;
        for (int k=x.first; k<x.end; ++k) d+=part[k].transfer(h);
        return d*cell_area/breadth+helper*x.length*h;
    }

    // At one water level each bank has a piecewise linear transfer.
    // The slopes and intercepts are summed.
    double straight(const Node& x, double h, double& intercept) const {
        intercept=0.;
        if (h<=0.) return x.length;
        double steep=0.;
        for (int k=x.first; k<x.end; ++k) {
            const Part& y=part[k];
            if (h<=y.breakpoint) steep+=y.middle;
            else {
                steep+=y.upper;
                intercept+=(y.middle-y.upper)*y.breakpoint;
            }
        }
        intercept*=cell_area/breadth;
        return steep*cell_area/breadth+helper*x.length;
    }

    bool other_branch(const Node& x, double added) const {
        if (std::abs(added)<1.e-16) return false;
        if ((added<=0.)!=(x.branch<=0.)) return true;
        if (added>0.) for (int k=x.first; k<x.end; ++k) {
            double l=part[k].breakpoint;
            if ((added<=l)!=(x.branch<=l) && std::abs(added-l)>1.e-16) return true;
        }
        return false;
    }

    // For fixed edge slopes the break in storage is handled exactly.
    // The level h is relative to the section rim. The stored surplus divided by width
    // is length*h; above the rim it is the increment of side exchange.
    // The set of saturated parts is corrected during root finding.
    bool proposal(int left_side, int right_side) {
        for (int k=0; k<iteration_limit; ++k) {
            double incoming=0., carried_over=0., ratio=0., previous=0.;
            for (int i=left_side; i<=right_side; ++i) {
                Node& x=p[i];
                double intercept;
                double storage=straight(x,x.branch,intercept);
                if (!storage) {
                    // On a flat branch only help the main diagonal of the proposal.
                    // The original equation decides acceptance.
                    storage=1.e-9*min(part[x.first].upper*cell_area/breadth,x.length);
                    double first=part[x.first].breakpoint;
                    for (int k=x.first+1; k<x.end; ++k) first=min(first,part[k].breakpoint);
                    intercept=-storage*std::clamp(x.h,0.,first);
                }
                const double r=storage*x.h+intercept-x.begins+(x.q-incoming);
                // Tridiagonal system with the main diagonal formed as a positive sum,
                // because the parts are short.
                const double remained=storage+carried_over;
                const double diagonal=remained+x.a;
                previous=ratio*previous-r;
                x.increment=previous/diagonal;
                ratio=x.a/diagonal;
                carried_over=x.b*(remained/diagonal);
                x.right_side=x.b/diagonal;
                incoming=x.q;
            }
            bool correct=true;
            double next_i=0.;
            for (int i=right_side; i>=left_side; --i) {
                Node& x=p[i];
                next_i=x.increment+x.right_side*next_i;
                x.base=x.h+next_i;
                if (other_branch(x,x.base)) {
                    x.branch=x.base;
                    correct=false;
                }
            }
            if (!correct) continue;
            for (int i=left_side; i<=right_side; ++i) {
                Node& x=p[i];
                std::swap(x.base,x.h);
                x.h=max(min(x.begins/x.length,-half),x.h);
            }
            return true;
        }
        return false;
    }

    // Implicit Euler divided by width. The change in stored water, the transfer over
    // the right edge and the negative of that over the left edge add up to zero.
    bool solve(int left_side, int right_side, double dt) {
        double last=0., step_size=1.;
        for (int it=0; ; ++it) {
            double incoming=0., remainder=0., norma=0., previous_error=0.;
            bool done=true;
            for (int i=left_side; i<=right_side; ++i) {
                Node& x=p[i];
                x.a=x.b=x.q=0.;
                if (i<right_side) x.q=edge(i,dt,x.a,x.b);
                const double length=x.length;
                x.branch=x.h;
                const double r=store_fn(x,x.h)-x.begins+(x.q-incoming);
                if (!std::isfinite(r) || !std::isfinite(x.a) || !std::isfinite(x.b)) throw 5;
                norma+=std::abs(r);
                remainder=max(remainder,std::abs(r));
                // With a steep rating curve the rounding error of the two level
                // storages also shows in the residual. Propagate it with the local
                // derivatives of the two edges.
                const double error=i<right_side ? 8*std::numeric_limits<double>::epsilon()
                    *(std::abs(x.q)+x.a*std::abs(x.h)+x.b*std::abs(p[i+1].h)) : 0.;
                if (!std::isfinite(error)) throw 5;
                if (std::abs(r)>1.e-11*length+2.e-16+previous_error+error) done=false;
                // With very small storage the rounding estimate alone is not enough.
                // Net outflow must not reach into the lower half.
                if (x.q>incoming && x.q-incoming>max(0.,x.begins+half*length)) done=false;
                previous_error=error;
                incoming=x.q;
            }
            if (done) {
                if (!helper) remainder_max_m3=max(remainder_max_m3,remainder*breadth);
                return true;
            }
            if (it==iteration_limit) return false;
            ++iteration_count;
            iteration_max=max(iteration_max,it+1);
            if (it && norma>=(1.-.25*step_size)*last) {
                if (step_size<=1./1024) return false;
                step_size*=.5;
                for (int i=left_side; i<=right_side; ++i) p[i].h=.5*(p[i].h+p[i].base);
                continue;
            }
            last=norma;
            step_size=1.;
            if (!proposal(left_side,right_side)) return false;
        }
    }

    // A flat segment is possible between the dry and the saturated branch. If the
    // joint step stalls there, bracket the local monotone balances going forward
    // and backward. The result is then checked with the same joint residual test.
    bool repair(int left_side, int right_side, double dt) {
        if (solve(left_side,right_side,dt)) return true;
        // In the flat pressure range the volume no longer determines the pressure.
        // Start from an auxiliary solution, then accept only a transfer verified with
        // the residual of the original equation.
        for (helper=.001; helper>=1.e-12; helper*=.1) solve(left_side,right_side,dt);
        helper=0.;
        if (solve(left_side,right_side,dt)) return true;
        for (int k=0; k<3; ++k) {
            for (int direction : {1,-1}) {
                for (int i=(direction>0 ? left_side : right_side); i>=left_side && i<=right_side; i+=direction) {
                    Node& x=p[i];
                    const double l=x.length;
                    auto balance = [&](double h) {
                        x.h=h;
                        double a,b;
                        double output=i<right_side ? edge(i,dt,a,b) : 0.;
                        double incoming=i>left_side ? edge(i-1,dt,a,b) : 0.;
                        return store_fn(x,h)-x.begins+(output-incoming);
                    };
                    const double tolerance=1.e-12*l+2.e-17;
                    if (std::abs(balance(x.h))<=tolerance) continue;
                    double bottom=min(x.begins/l,-half);
                    double top_level=max(.01,x.h);
                    for (int j=0; balance(top_level)<0.; ++j) {
                        if (j>=48) return false;
                        top_level*=2.;
                    }
                    for (int j=0; j<56; ++j) {
                        const double middle=.5*(top_level+bottom);
                        const double r=balance(middle);
                        if (std::abs(r)<=tolerance) break;
                        if (r>0) top_level=middle;
                        else bottom=middle;
                    }
                }
            }
            if (solve(left_side,right_side,dt)) return true;
        }
        return false;
    }

    // Walk the breakpoints of the banks to find the excess pressure that releases the
    // given surface surplus. If the strip is full, the surplus is split between the
    // banks at this common level.
    double pressure(const Node& x, double surplus) const {
        double lower=0.;
        for (;;) {
            double steep=0., next_i=std::numeric_limits<double>::infinity();
            for (int j=x.first; j<x.end; ++j) {
                const Part& y=part[j];
                if (y.breakpoint>lower) {
                    next_i=min(next_i,y.breakpoint);
                    steep+=y.middle;
                } else steep+=y.upper;
            }
            if (steep>0.) {
                double v=(next_i-lower)*steep;
                if (surplus<=v) return lower+surplus/steep;
                surplus-=v;
            }
            if (!std::isfinite(next_i)) throw 5;
            lower=next_i;
        }
    }

    void part_no(int left_side, int right_side, double dt, int depth, double* water,
              double* strip_passed, double* strip_q, double& transfer_m3) {
        for (int i=left_side; i<=right_side; ++i) {
            Node& x=p[i];
            x.enter=0.;
            for (int j=x.first; j<x.end; ++j) {
                Part& r=part[j];
                const double y=r.outer/r.fraction;
                const double beta=dt*r.velocity;
                const double b=beta/(1.+beta);
                r.enter=min(r.outer,r.fraction*b*max(0.,y+r.deviation));
                r.upper=r.fraction*b;
                r.breakpoint=max(0.,r.deviation>0. ? r.deviation-y/beta : -(r.deviation+y)/beta);
                r.middle=r.deviation>0. ? 0. : r.fraction*beta;
                x.enter+=r.enter;
            }
            const double t=min(0.,x.stored-x.volume)+x.enter;
            x.begins=t*cell_area/breadth;
            x.h=t<=0. ? x.begins/x.length : pressure(x,t);
        }
        if (left_side==right_side) p[left_side].q=0.;
        else if (!repair(left_side,right_side,dt)) {
            if (depth>=halving_limit) throw 5;
            ++halving_count;
            halving_max=max(halving_max,depth+1);
            for (int k=0; k<2; ++k)
                part_no(left_side,right_side,dt/2,depth+1,water,strip_passed,strip_q,transfer_m3);
            return;
        }
        double incoming=0.;
        for (int i=left_side; i<=right_side; ++i) {
            const double q=p[i].q;
            // The same edge transfer is subtracted from one place and added to the other.
            const double net=(incoming-q)*breadth/cell_area;
            Node& x=p[i];
            const double extra=(net-(x.volume-x.stored))+x.enter;
            x.stored=extra>=0. ? x.volume : x.stored+(net+x.enter);
            const double h=extra>0. && x.end-x.first>1 ? pressure(x,extra) : 0.;
            double remained=max(0.,extra);
            for (int j=x.first; j<x.end; ++j) {
                Part& r=part[j];
                // The remainder goes to the last contact, so rounding adds no extra
                // source or sink to the balance.
                const double extra_plus=j+1==x.end ? remained : min(remained,r.transfer(h));
                const double df=extra_plus-r.enter;
                remained-=extra_plus;
                r.outer+=df;
                if (df!=0.) exchange.push_back({row_line[j].c,df});
                water[j]=extra>=0. ? 2*half*row_line[j].ratio : x.stored*(row_line[j].length/x.length);
            }
            incoming=q;
            if (!q) continue;
            const auto& sender=q>0 ? x : p[i+1];
            const double m3=std::abs(q)*breadth;
            transfer_m3+=m3;
            if (cross_section) {
                // Book the successful substep, the two directions separately.
                // The edge appears at the last contact of the preceding store.
                double* row_end=cross_section+4*(x.end-1)+(q<0.);
                row_end[0]+=m3;
                row_end[2]=max(row_end[2],1000*m3/dt);
            }
            // The edge discharge belongs to the whole store. The volume is split by
            // contact length. The peak is marked on every sending cell involved, so
            // it cannot be summed on the map.
            for (int j=sender.first; j<sender.end; ++j) {
                const int c=row_line[j].c;
                strip_passed[c]+=m3*(row_line[j].length/sender.length);
                strip_q[c]=max(strip_q[c],1000*m3/dt);
            }
        }
    }

public:
    static constexpr double gradient_strip=1.e-5;
    static constexpr int iteration_limit=48, halving_limit=16;
    std::uint64_t iteration_count=0, halving_count=0;
    int iteration_max=0, halving_max=0;
    double remainder_max_m3=0.;

    StripTransfer(const std::vector<Strip>& row_line, double breadth, double deep_val, double strip_n,
              double cell_area, bool conducts, const double* z, double side, int n, double* metrics=nullptr)
            : row_line(row_line), breadth(breadth), half(deep_val/2), cell_area(cell_area), part(row_line.size()), storage(row_line.size()), cross_section(metrics) {
        Grid total_sum(n);
        for (const auto& s : row_line) total_sum[s.c]+=s.ratio;
        for (int j=0; j<int(row_line.size()); ++j) {
            const auto& s=row_line[j];
            part[j].fraction=s.ratio/total_sum[s.c];
            part[j].velocity=2*side*total_sum[s.c]/breadth;
            part[j].deviation=z[s.c]-s.z;
            if (!conducts || !j || !row_line[j-1].following || row_line[j-1].storage!=s.storage) {
                p.push_back({});
                p.back().first=j;
            }
            storage[j]=int(p.size())-1;
            p.back().end=j+1;
            p.back().length+=s.length;
            p.back().volume+=deep_val*s.ratio;
            if (!conducts || !s.following) ends.push_back(int(p.size())-1);
        }
        for (int i=0; i+1<int(p.size()); ++i) {
            auto& x=p[i];
            const auto& s=row_line[x.end-1];
            const double separation=.5*(x.length+p[i+1].length);
            x.multiplier=1./(std::sqrt(separation)*strip_n);
            x.smoothing2=(gradient_strip*separation)*(gradient_strip*separation);
            x.dz=s.z-row_line[x.end].z;
            x.ridge=s.threshold-s.z;
        }
    }

    // After the surface transfer the wet list already includes the new receivers.
    // The whole store takes part in mixing if any part of it is wet.
    void select_edges(const Grid& water, int n, double micro, const std::vector<int>& wet,
                 const std::vector<int>& strip_id) {
        active.assign(p.size(),0);
        if (p.empty()) return;
        for (int c : wet)
            for (int j=strip_id[c]; j>=0; j=row_line[j].same_place)
                if (water[n+j] || water[c]>micro) active[storage[j]]=1;
    }

    // Cells are added in the same order as in a full pass.
    template<class F>
    void receivers(const Grid& water, int n, F receiver) const {
        for (int i=0; i<int(p.size()); ++i) if (active[i])
            for (int j=p[i].first; j<p[i].end; ++j) if (water[n+j]) receiver(row_line[j].c);
    }

    void step_size(Grid& water, int n, double micro, double dt, double* strip_passed,
               double* strip_q, double& transfer_m3, bool tight=false) {
        int left_side=0;
        for (int right_side : ends) {
            if (tight && std::find(active.begin()+left_side,active.begin()+right_side+1,1)==active.begin()+right_side+1) {
                left_side=right_side+1;
                continue;
            }
            // Water below half the section does not flow. Supply is limited from both
            // sides, so blocks bounded by surely dry edges can be solved separately.
            double from_right=0., from_left=0.;
            bool exists_flag=false;
            for (int i=right_side; i>=left_side; --i) {
                if (tight && !active[i]) {
                    if (!from_right) continue;
                    active[i]=1;
                }
                auto& x=p[i];
                double outer=0.;
                x.stored=0.;
                for (int j=x.first; j<x.end; ++j) {
                    x.stored+=water[n+j];
                    Part& r=part[j];
                    const double y=max(0.,water[row_line[j].c]-micro);
                    r.outer=y*r.fraction;
                    // At most the water that can pass over the two banks enters from the
                    // surface storage. The upper bound computed with the full dt also
                    // holds when the step is halved.
                    if (y>0. && y+r.deviation>0.)
                        outer+=r.fraction*min(y,dt*r.velocity*(y+r.deviation));
                }
                // Each store has one water level. After parts on different soil have
                // infiltrated, level it even if both longitudinal edges are dry or
                // closed.
                if (x.end-x.first>1 && x.stored>0.) {
                    for (int j=x.first; j<x.end; ++j)
                        water[n+j]=x.stored>=x.volume ? 2*half*row_line[j].ratio
                                                       : x.stored*(row_line[j].length/x.length);
                }
                x.is_side=outer>0.;
                x.mobile_water=x.stored+outer-.5*x.volume;
                x.right_side=from_right=max(0.,from_right+x.mobile_water);
                exists_flag|=x.mobile_water>0. || outer>0.;
            }
            if (exists_flag) for (int i=left_side; i<=right_side; ++i) {
                if (tight && !active[i]) {
                    if (!from_left) {
                        left_side=i+1;
                        continue;
                    }
                    // Water can only come from the left. An initially dry store can take
                    // in half of the full section before passing water on.
                    active[i]=1;
                    auto& x=p[i];
                    x.stored=x.right_side=0.;
                    x.is_side=false;
                    x.mobile_water=-.5*x.volume;
                    for (int j=x.first; j<x.end; ++j) part[j].outer=0.;
                }
                from_left=max(0.,from_left+p[i].mobile_water);
                if (i<right_side && (from_left>0. || ((!tight || active[i+1]) && p[i+1].right_side>0.))) continue;
                if (left_side<i || p[i].is_side)
                    part_no(left_side,i,dt,0,water.data()+n,strip_passed,strip_q,transfer_m3);
                left_side=i+1;
            }
            left_side=right_side+1;
        }
    }

    void close_it(Grid& water, double& enter, double& exit_with, double* net=nullptr) {
        for (const auto& e : exchange) {
            water[e.c]+=e.change_delta;
            if (net) net[e.c]+=e.change_delta*cell_area;
            if (e.change_delta<0.) enter-=e.change_delta;
            else exit_with+=e.change_delta;
        }
        exchange.clear();
    }
};
