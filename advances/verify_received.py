"""从任意目录用 python -B 运行，需要 python-flint 0.9.0。

核对五维全零下界、七维端点、分箱和两份附录中的常数。连续区间、概率分解和极限见文稿。
"""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

from flint import arb, ctx


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def load_verifier(name):
    # 仅在本脚本的私有模块实例中设置参数。原文件保持不动。
    path = Path(__file__).resolve().parents[1] / "review/extension" / (name + ".py")
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def five():
    v = load_verifier("direct_seven")
    q = v.num(F(1, 20))
    rho = v.num(F(-19, 100))

    def C(k):
        u = q*k/5
        return v.bivar(u, q, v.quantile(u), v.quantile(q), rho)

    result = q+C(5)-C(2)-C(3)
    check(result > v.num(F("0.05011546")), "all-null witness")
    print("PASS five", result.str(18))


def seven():
    v = load_verifier("verify_seven")
    q = v.Q = F(1, 4_000_000)
    h = v.H = q / 7
    a = v.R = F(2, 5)
    b = v.S = F(1, 8)
    T = v.T = F(7, 10)
    v.model_check()
    check(v.quant(v.ball(q)) < -5, "x_q")
    check(v.quant(v.ball(T)) < v.ball(F(3, 5)), "gate")

    def C(i, p, rho):
        # 原程序直接返回除以 q 后的区间。
        return v.conditional(i * h, p, rho, 8192)

    gain = C(1, T, b) - C(2, T, b) / 2
    leak = (v.ball(F(2, 7)) - C(2, T, a)) / 3
    cost = (leak + 28 * C(5, 2*h, a)/75 + C(6, 2*h, a)/3
            + 13 * C(6, 4*h, a)/100 + 2 * C(7, q, b) + v.ball(27*q))
    print("10^6 D", (10**6 * gain).str(12), "10^6 E", (10**6 * cost).str(12))
    check(10**6 * gain > 416 and 10**6 * cost < 392, "endpoint")
    # 用另一种积分公式检查同一个二元边缘，避免调用秩二的三元降维公式。
    direct = load_verifier("direct_seven")
    def alternate(i, p, rho):
        x, y = v.ball(i*h), v.ball(p)
        return direct.bivar(x, y, direct.quantile(x), direct.quantile(y), v.ball(rho))/v.ball(q)

    gain2 = alternate(1, T, b) - alternate(2, T, b)/2
    cost2 = ((v.ball(F(2, 7))-alternate(2, T, a))/3 + 28*alternate(5, 2*h, a)/75
             + alternate(6, 2*h, a)/3 + 13*alternate(6, 4*h, a)/100
             + 2*alternate(7, q, b) + v.ball(27*q))
    check(gain.contains(gain2) and cost.contains(cost2), "second integral")
    print("Plackett", (10**6 * gain2).str(16), (10**6 * cost2).str(16))
    check(F(25, 26)*2/(1+a) > F(4, 3) and F(131, 100)**3 < F(9, 4), "diagonal")
    check(1-F(62, 63)*F(25, 26)+F(8, 63)*F(3, 25) < F(7, 100), "D slope")
    check(F(4, 21)*F(25, 26) > F(1, 6), "leak slope")
    check(1+arb(3).log()/25 < v.ball(F(21, 20)), "quantile ratios")
    for rho in (a, b):
        check(F(21, 20)*F(26, 25)*rho < 1, "positive coefficients")
        check(2*(1-F(21, 20)*rho)/(F(26, 25)*(1-rho**2)) > F(7, 6), "joint slope")
    check(7 * (arb(10)/arb(2).sqrt()).erfc()/2 > v.ball(q/10**17), "overlap of ranges")
    check(F(64, 1000)**100 < F(1, 10**17)**7, "small power")
    check(F(15, 10000)**6 > F(1, 10**17), "large power")
    check(416*F(64, 1000)-392*F(15, 10000) > 20, "margin")
    check(38*arb(-20).exp() < arb(1)/10**6, "angular error")
    print("PASS seven")


def shifts():
    ctx.prec = 160
    log2, log45 = arb(2).log(), arb(45).log()
    check(2*log45 < arb(49)/2 and 3*log45 < arb(49)/4, "overlap exponents")
    check(4*log45 < 50 and arb(45)**4 * arb(-50).exp()/2 < arb("0.001"), "null")
    check((1-2*log2/100).sqrt() > arb("0.99"), "lower quantile")
    check((1+8*log2/100).sqrt()+arb(1)/99 < arb("1.04"), "hazard")
    check(4*log2/(7*arb("0.99")) < arb("0.41"), "normal argument")
    phi = (-(arb("0.41")**2)/2).exp()/(2*arb.pi()).sqrt()
    check(arb("0.51").sqrt()*phi/arb("1.04") > arb(1)/4, "density")
    check((2*log2-arb(1)/16)/8 > arb("0.165"), "integrated gain")
    check(2*(-arb(49)/4).exp()/(7*arb.pi().sqrt()) < arb(8)/10**7, "pair tail")
    loss = arb(45)**2 * arb(90).sqrt() * 8 / 10**7
    check(loss < arb("0.016") and 44*F(165, 1000)/7 - F(16, 1000) > F(102, 100),
          "combined comparison")
    # 在 K=45 的端点直接计算式 (2) 及式 (3) 的二元概率。
    v = load_verifier("direct_seven")
    ctx.prec = 256
    z = arb(10)
    h = v.cdf(-z)
    q = 45*h
    a = arb("0.51").sqrt()
    p = v.cdf(a*z)

    def pair(x, y, rho):
        return v.bivar(x, y, v.quantile(x), v.quantile(y), rho)

    gain = (pair(2*h, p, -a)/2 - pair(h, p, -a))/h
    lower = (44*(1+gain) - 44*43*pair(2*h, q, a*a)/h)/45
    check(lower > arb("1.00473") > 1+990*q, "mean-shift witness")
    print("K=45, q", q.str(15), "FDR/q lower bound", lower.str(15))
    print("PASS shifts")


if __name__ == "__main__":
    five()
    seven()
    shifts()
