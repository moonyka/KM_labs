#include "../src/fit.hpp"
#include <iostream>

static void check(bool ok, const char* message)
{
    if (!ok) throw std::runtime_error(message);
}

int main(int argc, char** argv)
{
    try
    {
        check(argc == 2, "Expected data path");
        const std::string data = argv[1];
        const auto z = initialExtendedState({1,2,3,4,5,6});
        for (int i = 0; i < 6; ++i)
        {
            check(z[i] == i + 1, "Initial state");
            for (int j = 0; j < 6; ++j)
                check(z[6+6*i+j] == (i==j ? 1 : 0), "Initial STM");
        }
        StateMatrix a{};
        State b{};
        for (int i=0;i<6;++i)
        {
            a[i][i]=2;
            if(i>0) a[i][i-1]=.5;
            if(i<5) a[i][i+1]=.5;
            for(int j=0;j<6;++j) b[i]+=a[i][j]*(j+1);
        }
        const State x=solveNormal(a,b);
        for(int i=0;i<6;++i) check(std::abs(x[i]-i-1)<1e-12,"Normal equation solver");
        const CubicSpline line({10,20,30},{7,27,47});
        check(std::abs(line.derivative(22)-2)<1e-13,"Spline derivative");
        loadKernels(data);
        const auto obs = readObservations(data+"/obs_4.txt");
        const double begin=taiOffsetToET(obs.front().tai-obs.front().count)-3600;
        const double end=taiOffsetToET(obs.front().tai)+120;
        const State reference=ephemeris(-236,begin);
        const Gravity gravity=[&] {Gravity g(160);g.load(data+"/HgM009.sha");return g;}();
        const Dynamics dynamics(gravity);
        const VariationalTrajectory trajectory(dynamics,begin,end,reference,60);
        const auto phi0=trajectory.positionPartials(Epoch(begin));
        for(int i=0;i<3;++i)
            for(int j=0;j<6;++j)
                check(std::abs(phi0[i][j]-(i==j?1.:0.))<1e-12,"Initial position partials");
        const Stations stations(data);
        const Ramps ramps(data+"/ramps_4.txt");
        const LightTime light(stations,[&](Epoch t){return trajectory(t);});
        DopplerGeometry geometry{};
        const auto c=computeDoppler(obs.front(),ramps,light,stations,&geometry);
        const auto jac=dopplerPartials(obs.front(),geometry,ramps,stations,trajectory);
        const Epoch probe(begin+1200);
        const auto phi=trajectory.positionPartials(probe);
        double maxPos=0,maxDoppler=0;
        for(int j=0;j<6;++j)
        {
            const double scale=j<3?1.:.001;
            const double difference=.5*scale;
            State plus=reference,minus=reference;
            plus[j]+=difference;minus[j]-=difference;
            const NumericTrajectory tp(dynamics,begin,end,plus),tm(dynamics,begin,end,minus);
            const Vec numerical=(.5/difference)*(tp.mercuryRelative(probe)-tm.mercuryRelative(probe));
            for(int i=0;i<3;++i)
                maxPos=std::max(maxPos,std::abs(numerical[i]-phi[i][j])*scale);
            const LightTime lp(stations,[&](Epoch t){return tp(t);}), lm(stations,[&](Epoch t){return tm(t);});
            const double fd=(computeDoppler(obs.front(),ramps,lp,stations).computed-
                             computeDoppler(obs.front(),ramps,lm,stations).computed)/(2*difference);
            maxDoppler=std::max(maxDoppler,std::abs(fd-jac[j])*scale);
            std::cout<<"Column "<<j<<": scaled Moyer "<<jac[j]*scale<<", finite diff "<<fd*scale<<'\n';
        }
        std::cout<<"max scaled position difference: "<<maxPos<<" km\n";
        std::cout<<"max scaled Doppler difference: "<<maxDoppler<<" Hz\n";
        check(maxPos<1e-4,"Variational trajectory derivative mismatch");
        check(maxDoppler<.008,"Moyer derivative mismatch");
        check(std::isfinite(c.computed),"Doppler model");
        kclear_c();
        std::cout<<"PASS: normal equations, STM, spline derivative, Moyer derivative\n";
    }
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}

