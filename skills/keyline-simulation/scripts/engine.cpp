// One rain event. Units are m, s and water depth (m) averaged over the whole cell.
// The Python layer checks sizes, units and strip geometry.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace {
using std::max;
using std::min;
using Grid = std::vector<double>;

// The integral of the Green-Ampt equation between wetting states F and F+x, times K.
// For small x a series avoids subtracting two close numbers.
double elapsed(double f, double a, double x) {
    const double u = x / (f + a);
    if (u < 0.001)
        return f*u + a*u*u*(0.5 - u*(1./3 - u*(0.25 - u*(0.2 - u/6))));
    return x - a * std::log1p(u);
}

// Neighboring cells on the same soil often have the same saturated increment.
// Reuse the solution only for bit-identical inputs, before the water supply limit.
struct Capacity { double f=0, a=0, kt=0, x=0; };

// f: water already infiltrated in this soil patch. a: suction head × moisture deficit.
// kt: conductivity × time. r: water arriving evenly during that time. h: standing water at the start.
double sink(double f, double a, double kt, double r, double h, Capacity& previous) {
    const double incoming = r + h;
    if (!incoming || !kt) return 0;
    if (!a) return min(incoming, kt);
    if (incoming <= kt) return incoming;

    // Before ponding, the actual supply sets infiltration. The same holds if the
    // initial water runs out first, until ponding starts again.
    double before = 0;
    if (r > kt) {
        const double fp = a * kt / (r - kt);
        if (f < fp) {
            const double x = fp - f;
            if (!h && incoming <= x) return incoming;
            if (incoming > x && h < x && (x - h) * (kt / r) > elapsed(f, a, x)) {
                before = x;
                kt *= (incoming - x) / r;
                if (!kt) return before;
                f = fp;
            }
        }
    }
    if (previous.f==f && previous.a==a && previous.kt==kt) return min(incoming, before+previous.x);
    // F(t) >= sqrt(F(0)^2 + 2aKt). The upper bound this gives for the increment starts
    // the Newton iteration. Never take more than the available water.
    const double b = 2 * a * kt;
    double x = kt + b / (std::sqrt(f*f + b) + f);
    for (int i = 0; i < 12; ++i) {
        const double dx = (elapsed(f, a, x) - kt) * ((f+x+a) / (f+x));
        x -= dx;
        if (std::abs(dx) < 1e-14) {
            previous={f,a,kt,x};
            return min(incoming, before+x);
        }
    }
    throw 1;
}

struct Strip {
    int c;
    double length, z, ratio, f = 0;
    bool following;
    int storage, same_place;
    double threshold;
    bool returns_value=false; // Set on the first A of an A-B-A strip: the part two places on is the same cell.
};

struct Edge {
    int from_where, to_where;
    double water, requested, gradient, available_set;
};

// All requests are made from the same instant. The limit follows from the water that
// can still move and from the level difference between neighbors.
struct Transfer {
    Grid drawdown, rise, outgoing;
    std::vector<Edge> edges;
    explicit Transfer(int n) : drawdown(n), rise(n), outgoing(n) {}

    // q is per whole cell; level differences refer to the actual water surface.
    void perimeter_flow(int i, int j, double q, double head, double drop, double ai=1, double aj=1) {
        if (!std::isfinite(q) || !std::isfinite(drop) || !std::isfinite(head) || q < 0) throw 2;
        if (q == 0) return;
        double water=q;
        if (j>=0 && drop>=0.) {
            // A pair would level out when water/ai + water/aj = drop.
            water=min(q,drop*(ai/(ai+aj))*aj);
            drawdown[i]+=water/ai;
            rise[j]+=water/aj;
        }
        edges.push_back({i,j,water,q,drop,head*ai});
    }

    void level_limit() {
        for (auto& e : edges) {
            if (e.to_where>=0 && e.gradient>=0.) {
                // Account for several branches lowering and raising levels at once.
                // A tiny drop can limit only its own edge.
                const double change_delta=drawdown[e.from_where]+rise[e.to_where];
                if (change_delta>e.gradient) e.water*=e.gradient/change_delta;
            }
            outgoing[e.from_where]+=e.water;
        }
    }

    void remove_it(bool momentum) {
        if (edges.empty()) return;
        if (momentum) {
            for (const auto& e : edges) outgoing[e.from_where]=0.;
            edges.clear();
            return;
        }
        edges.clear();
        std::fill(drawdown.begin(),drawdown.end(),0.);
        std::fill(rise.begin(),rise.end(),0.);
        std::fill(outgoing.begin(),outgoing.end(),0.);
    }
};

#include "strip.h"

constexpr double gravity = 9.81;

// Local acceleration on the surface. The signed unit discharge (m²/s) of the two
// directions lives on the east and south edges. The outer ring has edge indices too.
struct Momentum {
    int n, w;
    Grid q, h, b;
    std::vector<int> active, earlier_one;
    double discarded=0., half=0., one=0., movement=0.;
    explicit Momentum(int n, int w) : n(n), w(w), q(2*n), h(2*n), b(2*n) {}

    // Each edge is computed once. Water must first reach a dry, higher bank.
    // There is no backflow or storage outside.
    void candidate(int i, int j, double deep_val, double step_size) {
        int e=min(i,j)+(std::abs(j-i)==1 ? 0 : n);
        h[e]=deep_val;
        b[e]=q[e]+(i<j ? step_size : -step_size);
        active.push_back(e);
    }
    double rate(int e) const { return h[e]>0. ? b[e]/h[e] : 0.; }

    void handover(Transfer& at, const Grid& water, const uint8_t* is_inside, const double* z,
                double micro, double dt, double cell, double roughness) {
        // The implicit friction term is the positive root of the quadratic written
        // for the vector, which also holds for large friction.
        const double r=dt*gravity*roughness*roughness;
        for (int e : active) {
            const bool x=e<n;
            const int i=x ? e : e-n, j=i+(x ? 1 : w);
            // On an outward edge only the inner cell's cross velocity is used. Two
            // separate catchments cannot affect each other through a shared outer
            // neighbor.
            auto side = [&](int c) {
                return is_inside[c] ? (x ? rate(n+c)+rate(n+c-w) : rate(c)+rate(c-1)) : 0.;
            };
            double cross=(side(i)+side(j))*h[e]*((is_inside[i] && is_inside[j]) ? .25 : .5);
            double size_val=std::sqrt(b[e]*b[e]+cross*cross);
            double discharge=2*b[e]/(1+std::sqrt(1+4*r*size_val/(h[e]*h[e]*std::cbrt(h[e]))));
            if (!std::isfinite(discharge)) throw 2;
            int u=discharge>0 ? i : j, v=discharge>0 ? j : i;
            if (!is_inside[u]) {
                discarded+=std::abs(discharge)*dt/cell;
                continue;
            }
            double head_depth=min(water[u]-micro,water[u]+min(0.,z[u]-z[v]));
            if (head_depth>0) at.perimeter_flow(u,is_inside[v]?v:-1-v,std::abs(discharge)*dt/cell,head_depth,-1.);
            else discarded+=std::abs(discharge)*dt/cell;
        }
        for (int e : earlier_one) q[e]=0.;
        earlier_one.clear();
    }
    void save(int u, int v, double discharge, double volume) {
        int e=min(u,v)+(std::abs(u-v)==1 ? 0 : n);
        q[e]=u<v ? discharge : -discharge;
        const double froude2=discharge*discharge/(gravity*h[e]*h[e]*h[e]);
        movement+=volume;
        if (froude2>.25) half+=volume;
        if (froude2>1.) one+=volume;
    }
    void remove_it(const Grid& water, const double* z, double micro, double eps) {
        // An edge that dried below the water film, or drew back behind a sill,
        // starts the next shower from rest.
        for (int e : active) {
            h[e]=0.;
            if (q[e]==0.) continue;
            int i=e<n ? e : e-n, j=i+(e<n ? 1 : w);
            if (q[e]<0.) std::swap(i,j);
            if (min(water[i]-micro,water[i]+(z[i]-z[j]))<=eps) q[e]=0.;
        }
        earlier_one.swap(active);
    }
};

// Water that has left by increasing times. Outside the run the discharge is zero.
double total_sum(const Grid& t, const Grid& output, double x, std::size_t& b) {
    while (b<t.size() && t[b]<x) ++b;
    if (b==t.size()) return output.back();
    if (t[b]==x) return output[b];
    const double ratio=max(0.,x-t[b-1])/(t[b]-t[b-1]);
    return output[b-1]+(output[b]-output[b-1])*ratio;
}

// The five-minute moving average is piecewise linear. Its breakpoints are where the
// start or the end of the window can fall. With per-minute sampling both neighboring
// minute boundaries are tried, because 300 s is a whole multiple of 60 s.
double peak(const Grid& t, const Grid& output, bool per_minute, double& end) {
    double cs = 0;
    // This is the difference of two cumulative volumes. A later peak of the same size
    // can come out a few machine units larger through rounding of the sums.
    const double tolerance=32*std::numeric_limits<double>::epsilon()*output.back();
    end = 0;
    for (double from_i : {-300., 300.}) {
        std::size_t a=1, b=1;
        double previous=-1.;
        auto measure_it = [&](double x) {
            if (x<=previous) return;
            previous=x;
            const double volume=std::abs(total_sum(t,output,x,a)-total_sum(t,output,x+from_i,b));
            const double elapsed=max(300., max(x, x+from_i));
            // For equal peaks report the end of the first complete window.
            if (volume>0 && (!end || volume>cs+tolerance ||
                    (std::abs(volume-cs)<=tolerance && elapsed<end))) end=elapsed;
            cs=max(cs,volume);
        };
        for (double x : t) {
            if (per_minute) {
                measure_it(std::floor(x/60)*60);
                measure_it(std::ceil(x/60)*60);
            } else measure_it(x);
        }
    }
    return cs * 1000 / 300;
}
} // namespace

// Raise the version when array sizes or parameters between Python and C++ change.
extern "C" int run_simulation_v18(int n, int w, const double* z, const double* original, const uint8_t* is_inside, const double* k,
        const double* a, const double* outer, int blocks, const double* rain,
        int m, const double* line, double cell, double dt_max, double micro, double manning,
        double breadth, double section_cut, const double* multiplier, double strip_n, double f_max, double side,
        int conducts, int momentum, int resume, double* output, double* counter_ptr, double* time_series,
        int minute_count, double* minute_i, double* cross_section) try {
    // All fourteen maps of the output array and the metrics start from zero.
    const double cell_area = cell*cell, deep_val = section_cut/breadth;
    double *infil=output, *surface=output+n, *strip_zone=output+2*n, *peak_h=output+3*n, *outflowed=output+4*n, *passed_through=output+5*n;
    double *peak_q=output+6*n, *water_time=output+7*n, *net_flux=output+8*n;
    double *edge_q=output+9*n, *strip_passed=output+10*n, *strip_q=output+11*n;
    double *surf_net=output+12*n, *strip_net=output+13*n;
    Grid water(n+m), f(n), qx(n), qy(n), time_s{0}, out_m3{0};
    std::vector<int> inner, strip_id(n,-1);
    std::vector<Strip> row_line;
    double area_val = 0;
    for (int c=0; c<n; ++c) if (is_inside[c]) {
        inner.push_back(c);
        area_val += cell_area + outer[c];
    }
    for (int j=0; j<m; ++j) {
        const double* p=line+6*j;
        const int c=static_cast<int>(p[0]);
        const double ratio=p[1]*breadth/cell_area;
        if (!(ratio>0 && ratio<=1)) throw 2;
        if (!momentum && strip_id[c]>=0) {
            if (strip_id[c]+2!=j) throw 2;
            row_line[j-2].returns_value=true;
        }
        row_line.push_back({c,p[1],p[2],ratio,0,p[5]!=0,static_cast<int>(p[3]),strip_id[c],p[4]});
        if (momentum || strip_id[c]<0) strip_id[c]=j;
    }

    // Water above the microrelief depressions fills the strip. Only the part above
    // the rim returns from the strip to the surface; total water does not change.
    double strip_entry=0., strip_exit=0., strip_infil=0.;
    auto fill_up = [&](int c, int j) {
        double& s=water[n+j];
        if (row_line[j].returns_value) {
            // The two pieces share their overflow. They split the water they can take
            // in proportion to their free volumes, whatever way the line is walked.
            double& s2=water[n+j+2];
            const double a=deep_val*row_line[j].ratio, b=deep_val*row_line[j+2].ratio;
            const double output=max(0.,s-a)+max(0.,s2-b);
            water[c]+=output;
            strip_exit+=output;
            s=min(s,a);
            s2=min(s2,b);
            const double free_area=(a-s)+(b-s2);
            if (free_area>0) {
                const double q=min(free_area,max(0.,water[c]-micro));
                water[c]-=q;
                strip_entry+=q;
                s+=(a-s)*(q/free_area);
                s2+=(b-s2)*(q/free_area);
            }
            return;
        }
        const double q=min(deep_val*row_line[j].ratio-s, max(0., water[c]-micro));
        water[c]-=q;
        strip_entry+=max(0.,q);
        strip_exit+=max(0.,-q);
        s+=q;
    };

    Transfer at(n+m);
    const std::vector<Strip> empty_value;
    StripTransfer stripe(deep_val>0 ? row_line : empty_value,breadth,deep_val,strip_n,cell_area,conducts,z,side,n,
                    momentum && conducts && deep_val>0. ? cross_section : nullptr);
    double dt_min=dt_max, dt_large=0., dt_weight=0., wet_time=0.;
    Momentum edge(momentum ? n : 0, w);
    double peak_h_max=0., mobile_max=0., source_max=1., surf_requested=0., surf_reduction=0.;
    double strip_requested=0., strip_reduction=0.;
    if (momentum) for (int c : inner) source_max=max(source_max, 1.+outer[c]/cell_area);
    Capacity grass, subsoiled;
    bool watery=false;
    // In a rain pause water can only leave wet cells. Newly reached
    // neighbors are still added to the current balance.
    std::vector<int> wet, following;
    std::vector<uint8_t> appears(n);
    double resting=0.;
    double intake=0, release=0, begins=0;
    double rain_end=0., total_time=0.;
    for (int b=0; b<blocks; ++b) {
        total_time+=rain[2*b];
        if (rain[2*b+1]>0.) rain_end=total_time;
    }
    counter_ptr[29]=counter_ptr[30]=-1.;
    std::uint64_t searched=0, limited=0;
    double requested=0, reduction=0;
    constexpr double eps = 1e-12; // rounding tolerance for equal water levels (m)
    const int direction[]={1,-1,w,-w};
    for (int b=0; b<blocks; ++b) {
        const double previous_release=release;
        const double span_s=rain[2*b];
        const int n_items=max(1,static_cast<int>(std::ceil(span_s/dt_max)));
        double elapsed=0., remainder=0.;
        for (int step_map=1; elapsed<span_s; ++step_map) {
            if (step_map>=std::numeric_limits<int>::max()-1) throw 2;
            double dt=span_s/n_items, mm=rain[2*b+1]/n_items;
            if (momentum) {
                dt=min(dt_max,span_s-elapsed);
                const double forward=mobile_max+.001*source_max*rain[2*b+1]*dt/span_s;
                if (forward>0.) dt=min(dt,.5*cell/std::sqrt(2.*gravity*forward));
                // Compensated summation: leaves no rounding-sized artificial step at
                // the end that would distort the instantaneous peak.
                const double repaired=dt-remainder;
                double finish_end=elapsed+repaired;
                remainder=(finish_end-elapsed)-repaired;
                if (finish_end>=span_s-8*std::numeric_limits<double>::epsilon()*span_s) finish_end=span_s;
                dt=finish_end-elapsed;
                elapsed=finish_end;
                mm=rain[2*b+1]*(dt/span_s);
            } else elapsed=span_s*(double(step_map)/n_items);
            const double t=begins+elapsed;
            if (!(t>time_s.back()) || !std::isfinite(t)) throw 2;
            // A dry step with no water changes neither the storage nor F.
            if (!mm && !watery) {
                time_s.push_back(t);
                out_m3.push_back(release);
                continue;
            }
            // One time step can belong to two minutes. The full step length is weighted
            // by the time shared with each minute. Dry pauses are left out.
            if (minute_count) {
                const double front_end=time_s.back();
                for (int i=int(front_end/60.); i<minute_count && 60.*i<t; ++i) {
                    double shared=min(t,60.*(i+1))-max(front_end,60.*i);
                    if (shared>0.) {
                        minute_i[2*i]+=shared;
                        minute_i[2*i+1]+=shared*dt;
                    }
                }
            }
            dt_min=min(dt_min,dt);
            dt_large=max(dt_large,dt);
            dt_weight+=dt*dt;
            wet_time+=dt;
            intake += mm * 0.001 * area_val;
            const bool tight=momentum && !mm && 2*wet.size()<inner.size();
            const bool collect=momentum && (!mm || elapsed>=span_s);
            if (!tight) resting=0.;
            auto& cells=tight ? wet : inner;
            for (int c : cells) {
                if (tight) appears[c]=1;
                const double r=mm*0.001*(1+outer[c]/cell_area);
                const int j=strip_id[c];
                if (!r && !water[c] && (j<0 || !strip_zone[c])) continue;
                const double kt=k[c]*dt/3600000, suction=a[c]*0.001;
                auto infiltration = [&](double so_far, double rate, double water_column, Capacity& previous) {
                    if (so_far >= f_max) return 0.;
                    return min(sink(so_far,suction,rate,r,water_column,previous),f_max-so_far);
                };
                const double g=infiltration(f[c],kt,water[c],grass);
                f[c]+=g;
                const double h=water[c]+r;
                if (j<0) {
                    water[c]=h-g;
                    infil[c]+=g;
                } else {
                    auto strip_sink = [&](int i) {
                        Strip& s=row_line[i];
                        const double v=infiltration(s.f,kt*multiplier[i],water[c]+water[n+i]/s.ratio,subsoiled);
                        s.f+=v;
                        const double absorbed=s.ratio*max(0.,v-h);
                        water[n+i]-=absorbed;
                        strip_infil+=absorbed;
                        if (momentum) strip_net[c]+=absorbed*cell_area;
                        return v;
                    };
                    double total_sum=0., absorbed=0., stays=0.;
                    for (int i=j; i>=0; i=(momentum ? row_line[i].same_place : (row_line[i].returns_value ? i+2 : -1))) {
                        const double p=row_line[i].ratio, v=strip_sink(i);
                        absorbed+=p*v;
                        stays+=p*max(0.,h-v);
                        total_sum+=p;
                    }
                    const double grass_ratio=max(0.,1.-total_sum);
                    infil[c]+=grass_ratio*g+absorbed;
                    water[c]=grass_ratio*(h-g)+stays;
                    if (!momentum) fill_up(c,j);
                }
            }

            if (momentum) {
                for (int c : cells) {
                    const double h=water[c]-micro;
                    if (h<=eps) continue;
                    for (int d : direction) {
                        const int j=c+d;
                        const double slope=z[c]-z[j];
                        // The outer rim gradient comes from the common terrain. Earthwork
                        // must not switch between the two free-outflow assumptions.
                        const double gradient=resume && !is_inside[j] ? original[c]-original[j] : 0.;
                        const double dh=gradient>0. ? gradient : slope+(water[c]-water[j]);
                        if (dh<0. || (dh==0. && j<c)) continue;
                        double head_depth=min(h,water[c]+slope);
                        // Part sloping in one direction. If the previous discharge has
                        // the opposite sign, the edge depth is not changed.
                        const int u=c-d, e=min(c,j)+(std::abs(d)==1 ? 0 : n);
                        if (slope>0. && dh>0. && is_inside[u] && z[u]>z[c] && water[u]>micro &&
                            z[u]-z[c]+(water[u]-water[c])>0. && (c<j ? edge.q[e] : -edge.q[e])>=0.) {
                            const double back=water[c]-water[u];
                            double correction=0.;
                            if (is_inside[j] && water[j]>micro) {
                                const double forward=water[j]-water[c];
                                if (back*forward>0.)
                                    correction=std::copysign(2.*std::abs(back*forward/(back+forward)),forward);
                            }

                            head_depth+=.5*correction;
                        }
                        if (head_depth>eps) edge.candidate(c,j,head_depth,gravity*dt*head_depth*dh/cell);
                    }
                }
                edge.handover(at,water,is_inside,z,micro,dt,cell,manning);
            } else
            // Four shared cell edges. The Manning velocity is split over the two
            // components of the water surface gradient. No diagonal steps.
            for (int c : inner) {
                const double h=water[c], mobile_water=h-micro;
                if (mobile_water<=eps) continue;
                double dh[4];
                for (int d=0; d<4; ++d) {
                    const int j=c+direction[d];
                    dh[d]=max(0., (z[c]-z[j]) + (h-water[j]));
                }
                const double x=max(dh[0],dh[1]), y=max(dh[2],dh[3]);
                if (max(x,y)<=eps) continue;
                const double scale_max=dt / (cell*manning*std::sqrt(cell*std::sqrt(x*x+y*y)));
                const double base=scale_max*std::cbrt(mobile_water*mobile_water);
                for (int d=0; d<4; ++d) if (dh[d]>eps) {
                    const int j=c+direction[d];
                    const double head_depth=min(mobile_water,(z[c]-z[j])+h);
                    if (head_depth<=eps) continue;
                    const double rate=head_depth==mobile_water ? base : scale_max*std::cbrt(head_depth*head_depth);
                    // A negative target index means outflow; the edge direction is still needed.
                    at.perimeter_flow(c,is_inside[j]?j:-1-j,head_depth*rate*dh[d],head_depth,dh[d]);
                }
            }

            // Strip midpoint levels come from the actual line. The lower half only
            // stores. The distance between centers is the sum of the two half lengths.
            if (conducts && deep_val>0 && !momentum) for (int j=0; j+1<m; ++j) {
                if (!row_line[j].following) continue;
                int u=j, v=j+1;
                auto level = [&](int i) {
                    return water[n+i]/row_line[i].ratio + max(0., water[row_line[i].c]-micro);
                };
                const double d=(row_line[u].z-row_line[v].z)+(level(u)-level(v));
                if (std::abs(d)<=eps) continue;
                if (d<0) std::swap(u,v);
                const Strip &p=row_line[u], &q=row_line[v];
                const double mobile_water=water[n+u]/p.ratio-deep_val/2;
                const double head_depth=min(deep_val/2,level(u)-deep_val/2+min(0., p.z-q.z));
                if (min(mobile_water,head_depth)<=eps) continue;
                const double rh=breadth*head_depth/(breadth+2*head_depth);
                const double rate=std::cbrt(rh*rh)*std::sqrt(2*std::abs(d)/(p.length+q.length))/strip_n;
                at.perimeter_flow(n+u,n+v,breadth*head_depth*rate*dt/cell_area,min(mobile_water,head_depth),std::abs(d),p.ratio,q.ratio);
            }

            const auto previous_count=wet.size();
            auto receiver = [&](int c) {
                if (!appears[c]) {
                    resting-=infil[c];
                    appears[c]=1;
                    wet.push_back(c);
                }
            };
            searched+=at.edges.size();
            at.level_limit();
            for (const auto& e : at.edges) {
                // Only the outgoing edges share the movable water of a store.
                // With a higher transfer sill only the part above it counts.
                const double all_items=at.outgoing[e.from_where];
                if (!std::isfinite(all_items)) throw 2;
                const double q=all_items>e.available_set ? e.water*(e.available_set/all_items) : e.water;
                requested+=e.requested;
                if (q<e.requested) {
                    ++limited;
                    reduction+=e.requested-q;
                }
                water[e.from_where]-=q;
                if (e.to_where<0) {
                    release+=q*cell_area;
                    outflowed[e.from_where]+=q*cell_area;
                } else {
                    water[e.to_where]+=q;
                    if (tight) receiver(e.to_where);
                    if (e.from_where<n) {
                        // Only exchange inside the area is measured. Volume leaving
                        // over the boundary is already recorded per cell.
                        surf_net[e.from_where]-=q*cell_area;
                        surf_net[e.to_where]+=q*cell_area;
                    } else {
                        strip_net[row_line[e.from_where-n].c]-=q*cell_area;
                        strip_net[row_line[e.to_where-n].c]+=q*cell_area;
                    }
                }
                if (e.from_where>=n) {
                    strip_requested+=e.requested;
                    strip_reduction+=e.requested-q;
                    const int c=row_line[e.from_where-n].c;
                    counter_ptr[2]+=q*cell_area;
                    strip_passed[c]+=q*cell_area;
                    strip_q[c]=max(strip_q[c],q*cell_area*1000/dt);
                } else {
                    const int c=e.from_where, d=(e.to_where<0 ? -1-e.to_where : e.to_where)-c;
                    surf_requested+=e.requested;
                    surf_reduction+=e.requested-q;
                    if (momentum) edge.save(c,c+d,q*cell/dt,q*cell_area);
                    passed_through[c]+=q*cell_area;
                    edge_q[c]=max(edge_q[c],q*cell*1000/dt);
                    if (d==1 || d==-1) qx[c]+=d*q;
                    else qy[c]+=d>0 ? q : -q;
                }
            }
            at.remove_it(momentum);
            if (deep_val>0 && momentum) {
                // The surface storage is measured after the transfer already made.
                if (tight) stripe.select_edges(water,n,micro,wet,strip_id);
                stripe.step_size(water,n,micro,dt,strip_passed,strip_q,counter_ptr[2],tight);
                stripe.close_it(water,strip_entry,strip_exit,strip_net);
            }

            if (tight) {
                if (deep_val>0.) stripe.receivers(water,n,receiver);
                if (wet.size()>previous_count) {
                    auto added=wet.begin()+previous_count;
                    std::sort(added,wet.end());
                    std::inplace_merge(wet.begin(),added,wet.end());
                }
            }
            double stored=resting, surf_m3=0, strip_m3=0, surf_m2=0, h_max=0;
            watery=false;
            following.clear();
            for (int c : cells) {
                if (tight) appears[c]=0;
                const int j=strip_id[c];
                if (j>=0) {
                    if (!momentum) fill_up(c,j);
                    strip_zone[c]=0.;
                    for (int i=j; i>=0; i=(momentum ? row_line[i].same_place : (row_line[i].returns_value ? i+2 : -1))) {
                        if (water[n+i]<-eps || !std::isfinite(water[n+i])) throw 2;
                        strip_zone[c]+=(water[n+i]=max(0.,water[n+i]));
                    }
                }
                if (water[c]<-eps || !std::isfinite(water[c])) throw 2;
                surface[c]=water[c]=max(0.,water[c]);
                h_max=max(h_max,surface[c]);
                surf_m3+=surface[c]*cell_area;
                strip_m3+=strip_zone[c]*cell_area;
                if (surface[c]>.5) surf_m2+=cell_area;
                peak_h[c]=max(peak_h[c],surface[c]);
                if (surface[c]+eps>=0.005) water_time[c]+=dt;
                if (qx[c] || qy[c]) {
                    const double q=std::hypot(qx[c],qy[c]);
                    net_flux[c]+=q*cell_area;
                    peak_q[c]=max(peak_q[c],q*cell*1000/dt);
                    qx[c]=qy[c]=0;
                }
                if (surface[c]+strip_zone[c]>0) {
                    watery=true;
                    if (collect) following.push_back(c);
                } else if (collect) resting+=infil[c];
                stored+=surface[c]+strip_zone[c]+infil[c];
            }
            if (collect) wet.swap(following);
            mobile_max=max(0.,h_max-micro);
            if (momentum) edge.remove_it(water,z,micro,eps);
            if (h_max>peak_h_max) {
                peak_h_max=h_max;
                counter_ptr[9]=t;
                counter_ptr[10]=surf_m3;
                counter_ptr[11]=surf_m2;
            }
            counter_ptr[12]=max(counter_ptr[12],surf_m2);
            // After the last rain, surface plus strip storage is an upper bound
            // on further outflow and infiltration.
            if (t>=rain_end && intake>0.) {
                if (counter_ptr[29]<0. && surf_m3+strip_m3<=.01*intake) counter_ptr[29]=t-rain_end;
                if (counter_ptr[30]<0. && surf_m3+strip_m3<=.001*intake) counter_ptr[30]=t-rain_end;
            }
            const double error=std::abs(intake-release-stored*cell_area);
            if (!std::isfinite(error) || error>1e-8*max(1.,intake)) throw 3;
            counter_ptr[1]=max(counter_ptr[1],error);
            time_s.push_back(t);
            out_m3.push_back(release);
        }
        time_series[b]=release-previous_release;
        begins+=span_s;
    }
    if (!std::isfinite(requested)) throw 2;
    counter_ptr[0]=peak(time_s,out_m3,false,counter_ptr[7]);
    counter_ptr[3]=double(time_s.size()-1);
    counter_ptr[4]=searched ? double(limited)/searched : 0.;
    counter_ptr[5]=requested ? reduction/requested : 0.;
    counter_ptr[13]=surf_requested ? surf_reduction/surf_requested : 0.;
    counter_ptr[14]=strip_requested ? strip_reduction/strip_requested : 0.;
    counter_ptr[15]=edge.movement ? edge.half/edge.movement : 0.;
    counter_ptr[16]=edge.movement ? edge.one/edge.movement : 0.;
    counter_ptr[17]=(edge.discarded+surf_requested)>0. ? edge.discarded/(edge.discarded+surf_requested) : 0.;
    counter_ptr[18]=double(stripe.iteration_count);
    counter_ptr[19]=stripe.iteration_max;
    counter_ptr[20]=double(stripe.halving_count);
    counter_ptr[21]=stripe.halving_max;
    counter_ptr[22]=stripe.remainder_max_m3;
    counter_ptr[23]=wet_time ? dt_min : 0.;
    counter_ptr[24]=dt_large;
    counter_ptr[25]=wet_time ? dt_weight/wet_time : 0.;
    counter_ptr[26]=strip_entry*cell_area;
    counter_ptr[27]=strip_exit*cell_area;
    counter_ptr[28]=strip_infil*cell_area;
    counter_ptr[6]=peak(time_s,out_m3,true,counter_ptr[8]);
    std::size_t intersect_it=1;
    const double last=min(300.,time_s.back());
    counter_ptr[31]=1000*(release-total_sum(time_s,out_m3,time_s.back()-last,intersect_it))/last;
    counter_ptr[32]=rain_end;
    for (int c : inner) {
        // The net internal supply of the strip is the final storage plus the water
        // seeped out of the strip, minus the net inflow from the surface. So mixing
        // between cells within a shared store shows up too.
        if (momentum) strip_net[c]+=strip_zone[c]*cell_area;
        infil[c]*=1000;
        surface[c]*=1000;
        strip_zone[c]*=1000;
        peak_h[c]*=1000;
    }
    return 0;
} catch (int error) {
    return error;
} catch (...) {
    return 4;
}
