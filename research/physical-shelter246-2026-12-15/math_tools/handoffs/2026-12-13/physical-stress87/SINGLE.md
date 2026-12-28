# 把逐带 Ward 界返回单条原曲线

由 [ALLWORDS (81)–(84)](ALLWORDS.md) 和 [LIFT (2)](LIFT.md)，可以把真实平移荷的约束写成只用同一个物理函数 \(C(t)\) 的不等式。它排除一些同时满足两个紫外首项、全部低端逆矩指数为零、两种谱下缘均为零的正谱。这里不给实际 Wilson 曲线预设幂律。

## 1　单曲线不等式

固定 \(N\ge10\)，作正平均
\[
     \mathfrak W_N(R)=
       \frac1{\Gamma(N)}\int_0^\infty u^{N+1}e^{-u}W(Ru)\,du .
\]
它有限，因零端 \(W(t)=O(t^{-8})\)。对 \(R\ge1\)，任意 \(\epsilon>0\)，有
\[
 \boxed{\displaystyle
       C(R)\lesssim_{N,\epsilon}
            R^{6+\epsilon} S_N(1/R)
       \lesssim_{N,\epsilon}R^{8+\epsilon}\mathfrak W_N(R).}      \tag{98}
\]
任一固定原局域场词的 \(\nu_A((1/(2R),1/R])\) 也有同一上界，常数另依赖于该词。由此对任意固定 \(0<\delta<1,\ D>0\) 还有
\[
 \boxed{\displaystyle
         C(R)\lesssim_{\epsilon,\delta,D}
                    R^{8+\epsilon}W(R^{1-\delta})+R^{-D}.}        \tag{99}
\]
比较均在同一提取内，常数可对各相和混合表共用。

先取原点 Fourier 值为一的固定实光滑紧支撑测试，涂抹实际 Minkowski 剪切得词 \(A\)。前锥上充分小的能量内，该测试 Fourier 模有统一正下界。故 \(d\omega\) 在低端各窗受常数乘 \(d\nu_A\) 控制。由 [READER (50)](../physical-shear86/READER.md) 证明中的密度非降性，\(\omega((0,h/2])\le\omega((h/2,h])\)。取 \(h=1/R\)，在 \(E\le h\) 用 (82)，其余低端用 \((2^{j-1}h,2^j h]\)，\(j\ge1\)。每段在 Laplace 积分中另有 \(e^{-2^{j-1}}\)，而 \(S_N(2^jh)\le 2^{Nj}S_N(h)\)。求和得 (98) 第一步。余下有固定正阈的能量段可用 \(C(1/2)\) 和统一指数衰减，因 \(S_N(h)\gtrsim h^N\) 可吸收。

对 \(t>0\) 及 \(m=\sqrt s\)，由 \(E-m\le\sqrt{E^2-m^2}\le E\) 得
\[
       e^{-tm}\le 4\pi^2 t^2\Delta(t;s)
                                 \le (1+tm)e^{-tm}.
\]
故以 \(d\rho_W\) 为 (2) 的总标量谱，
\[
 4 S_N(1/R)\le\int(1+R\sqrt s)^{-N}d\rho_W(s)
 \le 4\pi^2R^2\mathfrak W_N(R)
 \le (N+1)\int(1+R\sqrt s)^{-N}d\rho_W(s).                       \tag{100}
\]
这里最后一项用 \(R\sqrt s/(1+R\sqrt s)\le1\)。这证明 (98) 第二步。为证 (99)，在 \(u\ge R^{-\delta}\) 用 \(W\) 递减，在 \(0<u<R^{-\delta}\) 用 \(W(t)\lesssim t^{-8}+t^{-6}\)。小段贡献至多为常数乘 \(R^{-8-\delta(N-6)}+R^{-6-\delta(N-4)}\)。选择固定而足够大的 \(N\) 即可。

## 2　有界质量方差时的额外约束

若 \(m_D=0,\ \limsup\mathcal V<\infty\)，则 [LONGITUDINAL (52)](LONGITUDINAL.md) 给 \(q=-tW'/W\le p\) 在充分远处成立，其中可取某个固定 \(p\ge6\)。选 \(N>p+10\)，即有 \(\mathfrak W_N(R)\lesssim W(R)\)。事实上当 \(T\le uR\le R\) 时用 \(W(uR)\le u^{-p}W(R)\)，对更小的 \(u\) 用固定 \(T\) 以内的 \(O(t^{-8})\) 和 \(W(R)\gtrsim R^{-p}\)，对 \(u>1\) 用单调性。于是有
\[
 \boxed{\displaystyle
      W(R)/C(R)\gtrsim_\epsilon R^{-8-\epsilon},\qquad
      \liminf_{R\to\infty} R^8 W(R)\,U_R>0 .}                   \tag{101}
\]
第二式由 [FOURTH (92)](FOURTH.md) 和 (100) 得到。当 \(W/C\to0\)，它比用 \(C\) 的四阶矩约束更强。若实际混合表已具有限的质量方差上极限，则第二式的下极限为零与全相共同正隙等价，有隙方向用 [FOURTH (91)](FOURTH.md) 和 \(W\le C\)。这里没有从一条曲线的正性推出四阶矩上界。

## 3　仅看每一阶逆矩都会漏掉的反例

取 [SPECTRUM §3](SPECTRUM.md) 中相同的高端 \(\sigma_h,\rho_h\)，并令
\[
       c=0,\qquad \rho=\rho_h,\qquad
       d\sigma=d\sigma_h+
                 \sum_{j\ge1}\frac{s_j^2}{j^2}\,\delta_{s_j},
              \quad s_j=e^{-10^j}.
\]
它是正守恒张量二点模型，有相同两个紫外首项，\(m_D=m_2=0\)，且 \(\eta_2=\eta_*=0\)。每个额外的逆幂矩都已发散。实际上 \(H\) 仍慢变。对
\(s_j^{-1/2}\le t\le s_{j+1}^{-1/2}\)，用 [LONGITUDINAL §2](LONGITUDINAL.md) 的单位 \(d\nu_2\) 壳 \(H_2\)。第 \(j,j+1\) 项共 \(O(j^{-2})\)，更大的质量段指数小，更小的质量段由 \(H_2(0)>0\) 及连续性得
\[
                         H(t)\sim H_2(0)/j
\]
在整段一致。任一固定倍数的时间移动在足够远处至多跨一个边界，故慢变成立。

取 \(R_j=1/s_j\)。对 \(N=34\) 用 (100) 的最右端。前 \(j\) 个低质量原子满足 \(R_j\sqrt{s_i}\ge\sqrt{R_j}\)，故共给 \(O(R_j^{-17})\)。余下低质量原子满足 \(s_i\le R_j^{-10}\)，共给 \(O(R_j^{-20})\)。有固定正阈的高端给 \(O(R_j^{-34})\)，其加权积分由 (31) 或 (100) 有限。因而
\[
       \mathfrak W_{34}(R_j)=O(R_j^{-19}),\qquad
                   C(R_j)\asymp R_j^{-6}/j .
\]
这与 (98) 在 \(\epsilon=1\) 时矛盾。由于 (98) 末端与左端全由 \(C\) 固定，任何改换迹和自旋二分配但保持整条曲线的方法都不能补救这个模型。这里被否证的是它作为真实局域荷体系剪切读数的可能性。它本来就没有构造完整的高点相关函数。

