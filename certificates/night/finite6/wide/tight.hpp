// Conditional CDF bounds from the centered determinant and numerator polynomials.
struct Conditional {
    Normal norm;
    I a,b,c,da,db,dc,f,u,v;
    static constexpr I S=P/65536;
    Conditional(Interval x,Interval y,Interval z) {
        a=(x.lo+x.hi)/2;b=(y.lo+y.hi)/2;c=(z.lo+z.hi)/2;
        da=(x.hi-x.lo+1)/2;db=(y.hi-y.lo+1)/2;dc=(z.hi-z.lo+1)/2;
        f=Q-a*a/Q;
        u=c-a*b/Q;v=b-a*c/Q;
        I w=a-b*c/Q,g=Q-b*b/Q;
        I d=(f*g-u*u)/Q,l=da+db+dc;
        I r=(2*(abs(w)*da+abs(v)*db+abs(u)*dc)+l*l+2*da*db/Q*dc)/Q+32;
        auto m=pos(one-sq(x));
        norm.small=root(m.lo*max(I(0),d-r));
        norm.large=root(m.hi*max(I(0),d+r))+1;
    }
    Interval range(I x,I y,I z)const {
        I n=(f*z-u*x-v*y)/Q;
        I linear=abs((b*x+c*y-2*a*z)/Q)*da+abs(a*x/Q-y)*db+abs(a*y/Q-x)*dc;
        I quadratic=da*((db*abs(x)+dc*abs(y)+da*abs(z))/Q);
        I e=(linear+quadratic)/Q+64;
        return {n-e,n+e};
    }
};
