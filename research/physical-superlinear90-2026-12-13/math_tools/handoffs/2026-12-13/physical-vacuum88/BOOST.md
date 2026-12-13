# 双旋度荷、横向平均与近光锥应力

本页给出逐相一致并传到原混合表的估计。仅使用同一次十月 Wilson 运行，固定任意紧单群。记号 \(0,1,2,3\) 以时间在先，\(\eta=(+---)\)，\(\mathsf H\) 为正能生成元。

## 一　定理

沿用 [第 87 轮 LIFT (5)](../physical-stress87/LIFT.md) 的欧氏剪切 \(D=J_{11}-J_{22},\ C(t)=S(D(0)D(te_0)),\ H(t)=t^6 C(t)\)，类时静止 \(T_{12}\) 谱 \(\sigma\)、迹谱 \(\rho\) 和纵向光锥系数 \(c\)。\(s\) 为质量平方，\(\lambda_s(dp)=d^3p/((2\pi)^3 2E)\)。设
\[
 \begin{split}
 d\beta&=c\delta_0+s^{-2}\left(\tfrac43 d\sigma+\tfrac19d\rho\right),
 \qquad B_m(R)=\int_{[0,\infty)}(1+R\sqrt s)^{-m}d\beta(s),\\
 S_N(1/R)&=\int_{(0,\infty)}(1+R\sqrt s)^{-N}d\sigma(s),
 \qquad F_N(R)=R^6 S_N(1/R).
 \end{split}
\]
对任意固定 \(d>2,\ N\ge10,\ m\ge10,\ k\ge2\)（\(k\) 为整数），所有 \(R\ge1,\ M>0\) 有
\[
 \boxed{\begin{aligned}
 H(dR)^2 &\le C F_N(R) B_m(R)^{1-1/k},\\
 H(dR)&\le C R^3 B_m(R)^{(1-1/k)/2}
       \left(\sqrt{\sigma((0,M^2])}
               +e^{-RM}\sqrt{S_N(1/R)}\right).
 \end{aligned}}                                                   \tag{B1}
\]
特别 \(B_m(R)\) 可由共同常数替换。这将 [CHARGE (57)](../physical-stress87/CHARGE.md) 右端的 \(R^{12+2\epsilon}\) 降为 \(R^6\)。当 \(m\ge N\) 时还有
\[
             \boxed{B_m(R)\le C_{N,m,k} F_N(R)^{k/(k+1)}.}       \tag{B2}
\]
常数依赖固定运行与所示参数，不随相、\(R,M\) 改变。未假设长距幂律、谱密度、时空缩放极限或任意场的能量范数界。

## 二　同一真应力及阳性

[静止投影与光锥分解](../../../../scalar/ward_audit.md) 给未来零向量 \(n=(1,0,0,1)\) 的精确自谱
\[
        \langle T_{nn}T_{nn}\rangle^\wedge(dp)
                =\int (p\cdot n)^4\,\lambda_s(dp)\,d\beta(s).
 \tag{B3}
\]
真空项因 \(n^2=0\) 消失。事实上令 \(P=pp-s\eta\)，对 \(n\) 的四次收缩使无迹投影 \(PP+PP-\tfrac23 PP\) 给 \(4(p\cdot n)^4/3\)，迹投影给 \((p\cdot n)^4/9\)。四个指标都在同一个 \(n\) 上才有这种简化。这里没有把 \(T_{nn}\) 当成纯自旋二探针。

由第 87 轮 (5)，每个 \(d>d'>0\) 都有
\[
 \beta([0,R^{-2}])\ \lesssim_d\ H(dR)
       \ \lesssim_{d,d'}\ \int e^{-d'R\sqrt s}d\beta(s).
 \tag{B4}
\]
下界在 \(E\in[2/R,3/R]\) 使用角核的严格正下界，上界用 \(y=dRE\) 后的 \(y^5e^{-y}\) 尾部。结合[同相紫外首项 U1、U3](../../2026-12-12/physical-ward83/ULTRAVIOLET.md)与 \(H\) 在 \(R\ge1\) 的共同上界，
\[
 \beta([0,S])\le C(1+S),\quad
 \sigma((0,S])\le C S^2(1+S),\quad
 S_N(1/R)\le C_N R^{-4},\quad B_m(R)\le C_m\quad(R\ge1).
 \tag{B5}
\]
高端 \(\sigma((0,S])\sim(\dim\mathfrak g) S^3/(480\pi^2)\) 逐相一致。特别 \(0<R\le1\) 时 \(F_N(R)\gtrsim_N1\)。此高端事实只用在小尺度的拼接。

## 三　几何和原荷

取 \(0<a<\min(1/50,(d-2)/20)\)。近词支撑在
\(\max(|t|,|\mathbf x|)\le aR\) 内，远词支撑在同样的盒平移到
\[
              x=(\tau,\ell,0,0),\quad
              \tau=6aR,\quad\ell=(2+16a)R                       \tag{B6}
\]
后。时间荷测试支撑在 \(|t|\le(1+a)R\)。空间截断 \(\chi_R=\chi(\mathbf x/R)\) 在半径 \((1+4a)R\) 内为一，到 \((1+5a)R\) 外为零。平台边缘距近词至少 \((1+3a)R\)，超过最大时间差 \((1+2a)R\)。荷距远词至少 \((1+10a)R\)，超过最大时间差 \((1+8a)R\)。近远词也类空。

复述 [CHARGE (60)–(62)](../physical-stress87/CHARGE.md) 的局域荷。写
\[
 \begin{split}
 L_{\mu\nu}&=T_{\mu\nu}-\eta_{\mu\nu}\Theta/3,\qquad
 \Theta=\eta^{\mu\nu}T_{\mu\nu},\\
 \mathcal R_{ji}&=\partial_j^2 L_{ii}+\partial_i^2 L_{jj}
                        -2\partial_i\partial_j L_{ij},\\
 Q(f_R)&=\tfrac12\sum_{i=1}^3 \mathcal R_{j(i)i}
                      (f_R(t)x_{j(i)}^2\chi_R(\mathbf x)),\qquad j(i)\ne i .
 \end{split}
\]
每个 \(j(i)\) 为空间指标。所有击中平台边缘的项与近词交换，剩余权为 \(\sum_i L_{ii}=T_{00}\)。原 [Season、Reservation](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Charge.lean#L11-L49) 与 [Implement](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L53-L100) 于是给近词 \(A\) 上的 \([Q,A]\Omega=\pm\mathsf H A\Omega\)。对远词 \(D_x\) 和近词均对称，取绝对值有
\[
 \left|\partial_\tau\langle D_x\Omega,A\Omega\rangle\right|
                \le2\|Q\Omega\|\,\|D_x A\Omega\| .               \tag{B7}
\]
这里用 \([Q,D_x]=[A,D_x]=0\) 移项，只在共同多项式域算内积。

对单项，符号 \(-v_av_b L_{ab}\)，\(\mathbf v=p_j e_i-p_i e_j\)。\(v\cdot p=0\)，且 \(\mathbf v\) 在沿 \(\mathbf p\) 的 boost 下不变。标量和非零光锥上 \(L\) 与 \(pp\) 成正比，真空常数也被消掉。剩下的自谱为 \(\tfrac43|\mathbf v|^4\lambda_s d\sigma\)。无 \(s^{-1}\) 代价。取实紧光滑积分一测试 \(f_R(t)=R^{-1}\phi(t/R)\)，\(\phi\) 支撑在 \((-a,a)\)，或取
\[
 \widehat f_{R,M}(E)=\widehat\phi(RE)
             \cos(R\sqrt{E^2-M^2})/\cosh(RM).
\]
后者在零频率的值为一，实轴上满足实测试的共轭对称。原 Season 只要求实、紧支撑和积分一。后者整且指数型至多 \((1+a)R\)，由 Paley–Wiener 得所需支撑，实能轴乘子至多一，在 \(E\ge M\) 至多 \(2e^{-RM}\)。取 \(\mathbf u=R\mathbf p\)，空间 Fourier 权平方贡献 \(R^{10}\)，微分贡献 \(R^{-4}\)，壳积分 \(R^{-2}\)。时间涂抹吸收任意固定阶 \(N\)，故
\[
 \begin{split}
 \|Q(f_R)\Omega\|&\le C_N R^2\sqrt{S_N(1/R)},\\
 \|Q(f_{R,M})\Omega\|&\le C_N R^2
        \left(\sqrt{\sigma((0,M^2])}
                  +e^{-RM}\sqrt{S_N(1/R)}\right).
 \end{split}                                                     \tag{B8}
\]
第二行保留了阈上部分的原涂抹因子。每次先固定 \(M,R\) 后使用 Ward。

## 四　横向平均经实 boost 变成近光锥探针

令 \(\bar n=(1,0,0,-1)\)，取实 boost \(\Lambda_R\) 满足
\(\Lambda_R n=Rn,\ \Lambda_R\bar n=R^{-1}\bar n\)，
\(v=\Lambda_R e_0=(Rn+R^{-1}\bar n)/2\)。先取未 boost 的 \(T_{nn}(f_0)\)，\(f_0\) 为四维实光滑概率密度。对它作 [TRANSVERSE (T1)](TRANSVERSE.md) 的平均，\(K\) 预先取到 (T2) 覆盖 \(4k\) 阶。再把整个词用 \(\Lambda_R\) 作酉变换，记为 \(P_R\)。协变性给每一项 \(R^2 T_{nn}\)，平移导数方向成为 \(v\)。这是 \(T\) 对几何向量的张量收缩，boost 约定由 \(\alpha_x\mapsto\alpha_{\Lambda_R x}\) 固定。仍有
\[
           \|P_R^j\Omega\|\le C R^{-j}\qquad(1\le j\le2k).
 \tag{B9}
\]
所有概率密度可取支撑在各自单位坐标原点附近半径 \(a/20\) 内。横向平均本来只有 \(aR/20\)，内部的固定平移经 boost 至多放大 \(R\)。令远词为 \(D_x=\alpha_x P_R\)，近词 \(A\) 为 \(P_R\) 再在物理时间上作一次宽 \(aR/20\) 的概率平均，即用 \(R^{-1}q(t/R)\)，\(q\) 实非负光滑、支撑在 \((-a/20,a/20)\) 内。二者均符合 (B6)。也可省去这最后一次平均得到 (B1) 中去掉 \(B_m\) 的版本。

由 (B3)，利用 \(|p\cdot n|\le2E,\ |p\cdot v|\le R E\) 及最后一次时间平均的迅速衰减，
\[
 \|A\Omega\|^2
 \le C R^4\int d\beta(s)\int d\lambda_s(p)\,
                 E^4(RE)^{2K} |\widehat q(RE)|^2
 \le C_{K,m} R^{-2} B_m(R).                                     \tag{B10}
\]
其余概率测试的 Fourier 模至多一。最后的 \(R^{-2}\) 由 \(R\mathbf p\) 缩放得出。每一近词平移 \(P_{R,y}\) 与远词都类空，故
\[
 \|D_x^k P_{R,y}\Omega\|^2
       \le\|D_x^{2k}\Omega\|\ \|P_{R,y}^2\Omega\|
       \le C R^{-2k-2}.
\]
取平均，再由 \(\|D_x^j A\Omega\|\) 对整数 \(j\) 的对数凸性得
\[
                  \|D_x A\Omega\|\le C R^{-2} B_m(R)^{(1-1/k)/2}.
 \tag{B11}
\]
对数凸只用相邻阶 Cauchy–Schwarz，不引入自伴延拓。

## 五　下界的同号导数

写 \(y\) 为远词与近词支持中两点之差。由 (B6)，
\[
 y^0\ge4aR,\quad n\cdot y,\bar n\cdot y\ge2aR,\quad
 v\cdot y\ge a R^2,\quad
              0<-y^2\le (2+18a)^2 R^2 .
\]
在类空域标量壳值为
\[
 \Delta(y;s)=\frac1{16\pi^2}\int_0^\infty
                   u^{-2}\exp(-su+y^2/(4u))\,du .
\]
实 boost 去时间分量后，对 \(1/(2\sqrt{s+|\mathbf p|^2})\) 用 Gamma 积分并作三维高斯变换即得。固定 \(R\) 的支撑与光锥有正距离，\(s=0\) 时无穷端的 \(u^{-2}\) 也可积。由 (B5) 小 \(u\) 的指数吸收高质量及有限阶微分，可在支撑上通过各积分。

把 (T1) 两份导数都分部积分。由 (B3)，(B7) 左侧是以下表达式的概率平均，至多差总体符号 \((-1)^K\)，
\[
 R^4\int (n\cdot\partial)^4(v\cdot\partial)^{2K}
                     \partial_0\Delta(y;s)\,d\beta(s) .
\]
方向导数 \(w\cdot\partial\) 在此表示 \(y\mapsto y+\epsilon w\) 的导数。对指数的每个单导数贡献 \(w\cdot y/(2u)>0\)，每对配对贡献 \(w\cdot w'/(2u)\ge0\)，因为 \(e_0,n,v\) 都未来定向。所有项同号。只取全单导数项、令 \(u=R^2 z,\ r=R\sqrt s,\ b=2+18a\)，得逐壳下界
\[
     c_{a,K} R^{-3}
          \int_0^\infty z^{-7-2K} e^{-r^2 z-b^2/(4z)}\,dz .
 \tag{B12}
\]
幂数来自 \(R^4 R^{-2} R^{-4} R^0 R^{-1}=R^{-3}\)。在 \(r\le1\) 取 \(1\le z\le2\)，在 \(r>1\) 取 \(b/(2r)\le z\le(b+\epsilon)/(2r)\)。对任意固定 \(b<d'<d\) 选足够小的 \(\epsilon>0\)，(B12) 至少为 \(cR^{-3}e^{-d'r}\)。由 (B4) 得
\[
        |\partial_\tau\langle D_x\Omega,A\Omega\rangle|
                         \ge c R^{-3} H(dR).                     \tag{B13}
\]
\(K\) 可以很大但已固定，不随 \(R,M\) 选择。由 (B7)、(B8)、(B11) 和 (B13) 得逐相 (B1)。取相平均时分别对两个根号项作 Cauchy–Schwarz，再用 \(x^{1-1/k}\) 的凹性即得原混合表的同式。

## 六　去掉中间因子

令 \(\gamma=(1-1/k)/2\)。由 (B4)，
\[
 B_m(R)\ \lesssim\ \sum_{j\ge0} 2^{-mj} H(dR/2^j).
\]
对 \(2^j\le R\) 使用 (B1) 和逐点核比较
\[
 F_N(R/2^j)\le2^{(N-6)j}F_N(R),\qquad
 B_m(R/2^j)\le2^{mj}B_m(R).
\]
因 \(m\ge N\) 求和代价有界。其余项由 \(H(dt)\lesssim_d t^{-2}\) 在 \(0<t\le1\) 给 \(O(R^{-m})\)。于是
\[
 B_m(R)\le C F_N(R)^{1/2} B_m(R)^\gamma+C R^{-m}.
\]
\(F_N(R)\gtrsim R^{6-N}\) 来自共同固定质量窗上有正的 \(\sigma\) 量，由 U3 足够。吸收尾项得 (B2)。这一步未用 \(H\) 随 \(R\) 单调。推论和边界见 [WINDOWS](WINDOWS.md)。
