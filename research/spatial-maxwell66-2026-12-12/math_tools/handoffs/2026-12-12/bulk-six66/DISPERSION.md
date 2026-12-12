# 饱和时必须出现的联合谱

采用 [KINETIC](KINETIC.md) 的普通圆。\(P\) 同时与时间平移和反射交换，\(X=I-P=B_{\rm kin}/p\)。这里 \(p=2\) 的完整奇偶片更新尤其直接。设有固定 \(m>0,\ c_0>0\)，同一份 \(G\) 的分离镜像内积在所有需要的空距上满足
\[
                  C(d)\ge c_0 e^{-m d} .
\]
在固定位置的热跃迁有一致正权时 (668) 提供这一输入。也可先在每个固定物理区间取得同一系数的渐近下界。下述结论是关于人工动力学和时间平移的**联合**谱。没有将其解释为 Wilson 物理粒子的空间色散关系。

令 \(S_0\) 是沿镜像词向外移一格的酉时间平移，取 \(F_{ja}=S_0^j F_0\)。在复化的 \(L^2\) 上，\(S_0\) 与 \(X\) 交换。其联合谱变量记为 \(e^{i\theta},x\)，\(-\pi<\theta\le\pi\)。置
\[
       k=\theta/a,\qquad E=\frac{4x}{a^2}
                       =\frac{4B_{\rm kin}}{p a^2}\quad\text{的谱值}.
\]
记 \(G\) 的联合谱测度为 \(\rho\)。若对每个 \(\varepsilon>0\)，沿所取大盒和细格有
\[
                      \rho\{E\le m^2-\varepsilon\}\to0 ,
\]
则存在 \(K_0<\infty,\ b_0>0\)，对每个足够大的固定 \(T\) 在这些真实原格上
\[
   \boxed{\quad
      \liminf \rho\{|k|\le K_0,\quad
               |E-m^2-k^2|\le K_0^2/T\}\ \ge b_0 .
   \quad}                                                         \tag{681}
\]
极限要求 \(R\to\infty,\ a\to0\) 并可对每个固定 \(T\) 在盒内先细化。因而任何局部弱极限都在有限 \(k\) 的曲线 \(E=m^2+k^2\) 上有正质量。若低于 \(m^2\) 有非消失权，(670) 已给出的慢动力学障碍可以更强。本页只讨论恰好饱和的情形。

## 1　两个独立格点平均

取 \(\eta=(am/2)^2\)，
\[
     L_n(x)=T_n((1+\eta-2x)/(1-\eta)),\qquad
       \zeta=2\operatorname{artanh}\sqrt\eta .
\]
令 \(j\) 在 \(\lceil T/a\rceil,\ldots,2\lceil T/a\rceil-1\) 中均匀，令 \(l\) 独立均匀取 \(4,\ldots,\lfloor1/a\rfloor\)。取 \(T>2\)，原周期足以摆放这些镜像词。此时 \(j-l\) 在 (669) 允许的次数内，故
\[
  \left\langle F_0,S_0^{-j}L_{j-l}(X)G\right\rangle
        =\cosh((j-l)\zeta)\,C(ja)
        \ge c_0 e^{-m}/2=:b.                                      \tag{682}
\]
因为 \(\zeta\ge am,\ la\le1\)。令
\(H(\theta,x)=E_{j,l}[e^{-ij\theta}L_{j-l}(x)]\)。
有 \(b\le\|H(S_0,X)G\|\)。第二个平均的作用是将可能同步振荡的任意高频压掉。若只沿 \(l=4\) 取平均，下面的有限 \(k\) 结论没有同样的证明。

## 2　格点频率筛选

当 \(x\ge\eta\)，用 \(\psi\in[0,\pi]\) 表示
\(\cos\psi=(1+\eta-2x)/(1-\eta)\)。则 \(L_{j-l}(x)=\cos((j-l)\psi)\)。对余弦的两个频率分别求几何和。写 \(|v|_{2\pi}\) 为到 \(2\pi\mathbb Z\) 的距离，可用
\[
 |H|\le\frac12\sum_{\pm}
       \min\{1,\pi a/(T|\theta\pm\psi|_{2\pi})\}
                      \min\{1,2\pi a/\psi\}.                       \tag{683}
\]
零分母处取一。若 \(\psi>Ma\)，或两个 \(|\theta\pm\psi|_{2\pi}\) 都大于 \(Ma/T\)，右端至多 \(2\pi/M\)。其余处，对每个固定 \(M,T\)，充分细格上没有非零周期绕回，故
\[
   |k|\le 2M,\qquad
   |E-m^2-k^2|
      =|4(1-\eta)\sin^2(\psi/2)/a^2-k^2|
      \le 3M^2/T+O_{m,M}(a^2).
\]

当 \(\eta-a^2/(100T^2)\le x<\eta\)，设
\(\sigma=2\operatorname{arsinh}\sqrt{(\eta-x)/(1-\eta)}\)。
此时 \(L_{j-l}=\cosh((j-l)\sigma)\)，全表绝对值至多二。确实 \(j\le3T/a,\ \eta\le1/2\)，故 \((j-l)\sigma\le 6\sqrt2/10\)。固定 \(l\)，该系数关于 \(j\) 单调。分部求和用无权几何和上界，得到
\[
           |H|\le \min(2,4\pi a/(T|\theta|)).
\]
除 \(|k|\le M/T\) 外至多 \(4\pi/M\)，其余处
\(|E-m^2-k^2|\le (1/25+M^2)/T^2\)。

最后 \(x<\eta-a^2/(100T^2)\) 时，\(|H|\le e^{C_m T}\)，在固定 \(T\) 上由低谱消失条件可略去。这里不能同时让 \(T\) 随细化增大。先选 \(M\) 使 \(4\pi/M<b/2\)，再取 \(K_0=3M+1\)。由 (682) 和上述三段可得 (681)，例如取 \(b_0=b^2/8\)。取任意局部弱极限，先在每个紧闭管中保留质量，再按 \(T\to\infty\) 作递减交集即可。证毕。
