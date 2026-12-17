# 只暂存一张低动量表

2026-12-17，主控 SF32–45。输入为 [SF1–4](FAMILY.md) 及 [单场反设](CROSSING.md)。对同一时长 \(m=m_A\)，将四维位置上的流改成只搬运高频。所需上游按节列出。结论允许低频表的典型值不小，只要求其变动可控。

## 1　把力作功变成逐胞总作用改变量

在细胞 \(c\) 取 [U92](../physical-uniform147/README.md) 的均分作用。粗胞 \(x\) 含按起点分来的 \(4^4\) 细胞，令
\[
 {\cal Y}_x=\sum_{c\in x}\frac{\beta}{4}\sum_{p\subset c}
                        (1-\operatorname{Re}P_p),\qquad
 d_x=\langle D{\cal Y}_x,W\rangle .
                                                               \tag{SF32}
\]
每张面有四份，\(\sum{\cal Y}_x=Y,\ \sum d_x=\sum a_x\)。有邻胞流 \(F\) 使
\[
 a-d=\nabla^*F,\qquad E_{\rho,\sigma}(|F|^2+|d|^2)\le C .         \tag{SF33}
\]
按一张面的每根正边 \(e\) 给 \(D_eY_p\cdot W_e\) 分四份，沿长度至多绝对常数的格路向四个收款胞分发，符号按 \(\nabla^*\) 在源端取正。每条粗边的重叠有绝对上端。由于 \(|D_eY_p|^2\le 2Y_p\)，逐项用 [JC9](../physical-current174/INPUT.md) 的单面乘子及 \(\|W\|^2+\|DW\|^2\le C\)，得所述二次费用。这里不随意用一个顶点处的六面和代替 U92。

对 \(1\le r\le L\)，在粗网取实正交投影 \(\Pi\) 到 \(\omega_\theta\le r^{-2}\)，含常值。令
\[
 D_r=\operatorname{rank}\Pi\le C (L/r)^4,\quad
 \Delta_r=\sup_{0\le t\le1}\left|\Pi({\cal Y}(X_t)-{\cal Y}(X_0))\right|,
 \qquad G_r=E_{\rho,\sigma}|K_*(1-\Pi)a|^2 .
                                                               \tag{SF34}
\]
\(D_r\) 计实维，实基的正余弦一对和共轭复模一对等价。对 \(R\ge1,\ \delta=\Pr_*(\Delta_r\le R)\)，有
\[
 1-\Gamma_m^{(N+1)}\ge
    \frac{c(\delta-Ce^{-c M})_+^2}{1+G_r/N}
                    e^{-C R^2/N}-Ce^{-cNM},\qquad G_r\le C r^2.
                                                               \tag{SF35}
\]
证明保留所有交叉。逐线取
\[
 p=\Pi({\cal Y}(X_t)-{\cal Y}(X_0))+
                      (Y(X_0)-c_l)\mathbf1/M,\qquad
 J=K_*(1-\Pi)a+K_*\Pi\nabla^*F .
                                                               \tag{SF36}
\]
用 SF33 与 \(\nabla^*K_*\) 在去均值空间恒等，得
\(a-\nabla^*J=\Pi d=\dot p/\sqrt m\)。
故 SF2 的两式同时成立。取 SF18 的同一 \(l\)。第二项流平方用 \(K_*\Pi\nabla^*\) 为收缩，原律均值至多常数。其余同 SF18，末个粗界由 \(E|a|^2\le C\)。

## 2　点态控制低频表，沿线控制短峰

以下 \(\mathcal Z\) 为任一预定的非空闭集，包含在低动量空间，可有多个相距很远的分量。给定 \(R>0\)，假定距 \({\cal Z}\) 不超过 \(2R\) 的闭管中，每个连通分量直径至多 \(B R\)。写
\[
 \eta_R=\Pr_\rho\{{\rm dist}(\Pi{\cal Y},{\cal Z})>R\},\quad
 v_r=E_{\rho,\sigma}|\Pi d|^2\le C .
\]
则
\[
             \Pr_*(\Delta_r>BR)
             \le C\left(\eta_R+\sqrt{m v_r\eta_R}/R\right).       \tag{SF37}
\]
事实上起点距集合超过 \(R\) 的概率至多 \(C\eta_R\)。其余线若在 \(2R\) 内则全程落在同一连通分量。若曾超出，必在 \(R\) 外走过至少 \(R\) 长。用 \(\sqrt m\Pi d\) 的实际速度和 ZR5 一次 Cauchy 完成。它同时收取整个四维低频表的行程，没有对每个低频分别取最大再平方求和。

于是给 \(B\) 固定，若
\[
                 \eta_R\le c\min(1,R^2/(1+m v_r)),
 \qquad N\ge C_B(1+R^2+G_r),
                                                               \tag{SF38}
\]
有真 \(1-\Gamma_m^{(N+1)}\ge c_B>0\)。这里 \(c\) 取小。这个条件适用于指定裸点。下节先给一只原律的可测上端。

## 3　格胞压强仅需一个对称割线族

沿用 SF27 的 \(F(s)=V^{-1}\log Z_L(s)\)，取 \(\beta\) 为当前指定裸点。设
\[
 F(\beta(1+t))-F(\beta)-\beta F'(\beta)t
                   \le C_0(t^2+\lambda |t|),\qquad |t|\le t_0 ,
 \quad 0<t_0\le1/16 .
                                                               \tag{SF39}
\]
不需要导数版，只要把 \(F'(\beta)\) 换成某个共同实数 \(c\)，随后把中心换成每粗胞 \(-256\beta c\)。取原均值中心时，由 [U92](../physical-uniform147/README.md)，对任意低频单位向量 \(b\)，
\[
 \log E_\rho e^{t\langle b,{\cal Y}-E{\cal Y}\rangle}
       \le C(t^2+\lambda\sqrt V |t|),\qquad |t|\le c t_0 r^2 .     \tag{SF40}
\]
因为平移不变投影每行平方为 \(D_r/M\)，故 \(|b_x|\le C r^{-2}\)。给粗胞内每个细胞同一相对倾斜 \(-t b_x\)，求和用 \(256\sum_x b_x^2=256,\ 256\sum|b_x|\le16\sqrt V\)。原点处的线性项精确扣除。四维棋盘先沿一根轴再沿其余三轴，未交换正交投影与规变积分。

在实 \(D_r\) 维单位球取 \(1/2\) 网，用体积比较数目至多 \(5^{D_r}\)。模长 \(\ge2u\) 时必有网点配对 \(\ge u\)。取 \(u=C_1(\sqrt{D_r}+\lambda\sqrt V+\sqrt{\log(2+m)})\)，只要
\[
                 \sqrt{D_r}+\sqrt{\log(2+m)}\le c_1 t_0 r^2 ,
                                                               \tag{SF41}
\]
在 SF40 取 \(t=c_2(\sqrt{D_r}+\sqrt{\log(2+m)})\) 即得
\(\Pr\{|\Pi({\cal Y}-E{\cal Y})|\ge2u\}\le (2+m)^{-3}\)。
可以先定 \(c_2\) 与 \(c_1>0\) 保证 \(t\) 可用，再定充分大的 \(C_1\)，无需在 \(\lambda\sqrt V\) 的尺度倾斜。取单点集、\(B=4,\ R=2u\)，由 SF38 得
\[
 \boxed{\quad
 N\ge C(1+G_r+D_r+V\lambda^2+\log(2+m))
       \quad\Longrightarrow\quad 1-\Gamma_m^{(N+1)}\ge c .
 \quad}                                                         \tag{SF42}
\]
在 SF39 成立且 \(t_0\) 固定时，只用粗界 \(G_r\le C r^2\)，取
\(r=\lceil L^{2/3}\rceil\)。若 \(\log(2+m)\le L^2\) 则 SF41 成立，\(G_r+D_r\le C L^{4/3}\)。否则直接取 \(r=L\)，用 \(\log m=o(V)\)。故
\[
 N\ge C\big(L^{4/3}+V\lambda^2+\log(2+m)\big)
                                                               \tag{SF43}
\]
足够。SF27 非例外点取 \(\lambda=0\)。[DA1](../physical-audit149/README.md) 所有原点均可取 \(\lambda=C(1+\log\beta)^C/\beta^2\)。仅在有更精细压力输入或实测到 SF38 时，这个低频处理才会改变最大项。

## 4　把空间上的冷端小因子保留到截频之后

设 \(\beta=O(\log L)\)，\(L^{2/3}\le r\le L\)，
\(\log(2+m)\le r^4/\beta^{40}\)，则
\[
 \boxed{\quad
 G_r\le C(\beta^2+r^2d_*),\qquad d_*=\beta^{-3/2}.
 \quad}                                                         \tag{SF44}
\]
另取 [TT82–91](../physical-trace172/ALIGN.md) 的原格联合尾时，\(d_*=(1+\log\beta)^2/\beta^2\) 也行。下面证明这一频率版本，不能只在 SF17 中以 \(r\) 换 \(L\)。

* 把 [RT131–135](../physical-return171/LOCAL.md) 的大盒边换到 \(r/\beta^4\) 到 \(3r/\beta^4\) 间，取四的倍数。每盒点数 \(v\asymp r^4/\beta^{16}\)。RT133 的几何尾在任何固定次 \(V,\beta\) 幂后仍可略，RT134–135 的 \(p=\lfloor v/\beta^3\rfloor\) 原样适用。共至多 \(V\) 盒，\(\log V=o(v/\beta^{10})\)。TT13 的短路径、TT15 的邻盒平均、TT17 的全行长程尾均只用远小于新盒宽的 \(\beta\) 幂。[TT19](../physical-trace172/ROTATE.md) 用同一 \(v/\beta^6\) 阈值。取标架档时 TT77 用 \(v/\beta^8\) 及原先那张固定小盒网。故在整个格上仍有总例外至多 \(\exp(-c r^4/\beta^{26})\)，导数固定多项式，足以吸收 \(m\)。不要求将全格测量改为小盒试验。
* TT25 的空间乘子估计对权
\(w_\theta={\bf1}_{\omega_\theta>r^{-2}}/\omega_\theta\)
给出 \(C r^2(a+\beta^{-6})\)。事实上权不超过 \(2/(\omega_\theta+r^{-2})\)。后者对应正核，按 RT137 保留质量指数，其核至多
\(C (1+d)^{-2}e^{-c d/r}\)，\(d\) 是环距。热核常值上端 \(C L^{-4}\) 的积分在 \(t\ge L^2\) 另付 \(C r^2 L^{-4}e^{-L^2/r^2}\)，并入前式。每点到自身盒及近盒先用逐行界，付 \(C\beta^2(r/\beta^4)^2\)。远盒用 \(v a\) 乘逐盒核上端后分壳求和，付 \(Ca r^2\)。因此旧的 Schur 估计仍成立。对 TT17 逐带可同样保留 \(e^{-c s/\beta^{1/4}}\)。
* 按 [TT24–26](../physical-trace172/PHASE.md) 用上述缩小权，\(\sum w_\theta/M\le C\)，配置导数与锚点费用仍为 \(C\beta^2\)，近邻相位差由 \(w_\theta\omega_\theta\le1\) 支付。TT11 作用在 \(W\)，取 \(\phi=\Xi\overline{a_\theta}\) 后左端 \(2G_r+o(1)\)，各零阶余项的 Cauchy 另一因子只用刚证的空间上端。因此
\(2G_r\le C\beta^2+C\sqrt{G_r}(\beta+r/\sqrt m+r\sqrt{d_*})+o(1)\)。
这里式首个 \(r\) 是截频尺度，小盒内曲率与协变 Green 的尺度仍按 TT1–8 或 TT78–90 固定。得 SF44。

在 SF39 下取
\(r=\left\lceil\max\{(L^4/d_*)^{1/6},\,\beta^{10}\log(2+m)^{1/4}\}\right\rceil\)。
按 [DK15](../physical-dirac170/SHELL.md) 的 \(\log m\le C\beta L^3\) 可用 \(r\le L\)，且 SF41 成立。由
\(d_*\beta^{20}\sqrt{\log(2+m)}\le \log(2+m)+C d_*^2\beta^{40}\)，
SF42 改进为
\[
 \boxed{\quad
 N\ge C\big(L^{4/3}d_*^{\,2/3}+V\lambda^2+\log(2+m_A)\big)
 \ \Longrightarrow\
      1-\Gamma_{m_A}^{(N+1)}\ge c .
 \quad}                                                         \tag{SF45}
\]
\(V\lambda^2\) 是未知或粗估的能量漂移费。即使另证 \(\lambda=0\)，本页仍没有把 \(N\) 取到一。固定两份需有更低的有效表维数、更好的差分控制或其他机制。
