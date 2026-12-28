# 原始锚片的有限格动力学上端

这一版不要求预测器、短弧重抽或短圆热迹上端。
右侧只用一个有限区间内的高斯报告、两份真实后验样本，以及原边扩散的平衡自相关。
传播误差在原格**定量**控制。它允许报告所在片与测量所在片正好重合。
[双侧版](PAIR.md) 另有体积一致的初端上端，可分辨人工动力学的低谱。

## 1　可直接检验的量

令 \(G\subset U(q)\) 为给定表示。使用原普通时间圆，时间长 \(s\)，格距 \(a\le1\)，
\(s/a\) 偶数，四轴至少三步，物理空间体积 \(V_3\)，裸参数 \(\beta\ge1\)。
\(U=X_0\) 是真实锚空间片，共 \(n=3V_3/a^3\) 根边。每个矩阵按归一实 Hilbert–Schmidt
坐标放入 \(\mathbb R^h,\ h=2q^2\)，每个原边向量长一。
抽普通原场和独立标准高斯 \(N\)，给定报告
\(Y_r=\sqrt r\,U+N,\ 0\le r\le R\)。在给定 \(r,Y_r=y\) 后，真实后验为
\[
    \mu_{r,y}(dU_{\rm full})
       \propto \exp[-\beta S(U_{\rm full})-|y-\sqrt r X_0|^2/2]
                                           \prod_e dU_e .
\]
全部原边可动。写 \(D=\beta^{-1/2}\nabla,\ A_y=D^*D\)，伴随用此后验，
\(m=E[U\mid Y_r]\)。令
\[
 T_s=\frac{s^2}{768},\quad
 \ell=\frac{s}{32a},\qquad
 {\cal D}_{s,R}(A)=\frac{1}{2V_3}\int_0^R E\big\vert
        (I+T_s A_y/a^2)^{-1}(U-m)\big\vert^2 dr .                  \tag{N55}
\]
\(T_s\) 与 [PAIR](PAIR.md) 使用的时间常数不同。本页一律使用 (N55)。

记 \(S_s=\log\operatorname{Tr}(\mathsf T/\|\mathsf T\|)^{s/a}\)，
普通 Gauss 空间、全部扇区和重数保留。则对任意 \(R\ge1\) 有
\[
 \boxed{\qquad
 \frac{S_s}{V_3}
 \le \frac{36\beta}{a^3}\sqrt{\frac{2h}{R}}+
 \left[
   \sqrt{{\cal D}_{s,R}(A)}
      +\frac{4\sqrt3\,e^{-\ell}}{\ell^2}
                  \sqrt{\frac{3(1+h\log R)}{2a^3}}
 \right]^2 .
 \qquad}                                                           \tag{N56}
\]
这是有限格不等式。特别取 \(R=a^{-8}\)，在十月原调参上首项
\(O_G(\beta a)\) 消失，方括号里的加项小于任意格距幂。
这一版也允许上端本身随格距发散，未假设右侧已有连续极限。

**平衡读法。** 在给定 \(r,y\) 后，取普通平衡样本作起点，
以 \(e^{-t A_y}\) 更新一次，时长独立取形状二、尺度 \(T_s/a^2\) 的 Gamma 分布。
记起点和终点的原锚片为 \(U_0,U_1\)，另取一份同后验的独立锚片 \(U_2\)。
则 (N55) 等于
\[
             \frac1{2V_3}\int_0^R E\langle U_0,U_1-U_2\rangle\,dr.
\]
这是平方预解式的 Laplace 表示和后验均值的消去。
抽取报告的原场在给定报告后本来就有上述平衡分布，可以用作起点。
\(U_2\) 须给定**同一报告**独立抽样。无需拟合任何关于远片的预测。
此式不给出后验独立抽样的成本或统计误差上端。

## 2　有限区间的锚信息

在本页记
\(\langle f,g\rangle_R=\frac12\int_0^R E\langle f,g\rangle dr\)，
\(f=U-m,\ g=E[U\mid Y_r,X_{s/2}]-m\)。
由 [BRIDGE 第 2 节](BRIDGE.md) 的同一热方程分部积分，保留有限上限得到
\[
 p=\|f\|_R^2\le n(1+h\log R)/2,\qquad
 b=\|g\|_R^2=\langle f,g\rangle_R=I(Y_R:X_{s/2}).
\]
首式用常数零或 \(Y_r/\sqrt r\) 当估计器，平方误差至多 \(n\) 或 \(hn/r\)。
另一方面 \(S_s\le I(U:X_{s/2})\)，二者之差可由真锚的剩余信息支付，
\[
             S_s\le b+I(U:X_{s/2}\mid Y_R)
                    \le b+12\beta n\sqrt{2h/R}.                    \tag{N57}
\]

核对末步。令 \(Z\) 为除锚空间边之外的全部原边，\(P_u\) 为 \(U=u\) 下 \(Z\) 的条件律。
取给定 \(Y_R\) 后独立同分布的 \(U,U'\)。KL 关于第二输入凸，
且报告给定真锚后与其余场条件独立，故
\[
 I(U:X_{s/2}\mid Y_R)\le I(U:Z\mid Y_R)\le E\,D(P_U\Vert P_{U'}).
\]
任意固定 \(Z\)，逐边替换给
\(|S(u,Z)-S(u',Z)|\le6\sum_e|u_e-u'_e|\)，因为每边六面且单面差由酉不变性控制。
未归一密度对数和归一化常数对数各取一次这个上端，得
\(D(P_u\Vert P_{u'})\le 12\beta\sum_e|u_e-u'_e|\)。
最后 \(E|U-U'|^2\le2hn/R\)，即得 (N57)。

## 3　复预解式的有限格估计

本节证明适用于任意给定报告、任意单边附加势的传播式。
设 \(f_0,g_0\) 分别只读两张相距 \(d/a\) 格的空间片。记 \(Y=A_y/a^2\)。
对 \(\xi=1/4,\ \eta=\xi/2,\ z=\xi+i\omega\)，有
\[
  \left|\left\langle g_0,A_y(A_y+z^2)^{-1}f_0\right\rangle\right|
      \le\sqrt3\,\frac{|z|}{\xi}\,e^{-\eta d/a}\|f_0\|\|g_0\| .    \tag{N58}
\]
这里的 \(d\) 用物理距离。与只在实轴估计不同，(N58) 可在有多项式增长的源上作波滤波。

先取光滑输入，内积对第二变量线性。用 [CUT (N12)](CUT.md)
的 \({\cal B},W={\cal B}^*{\cal B}\)，
\(Z=D(A_y+z^2)^{-1}f_0\)，于是 \((W+z^2)Z=Df_0\)。
\(l_e\) 是时间中点到源片的圆距离，单位为格步。令
\(b_e=e^{\eta l_e},\ H=b Z,\ R_0=\|H\|\)，
\[
                F(t)=\langle H,e^{it l}W e^{-it l}H\rangle,\qquad
                E_0=F(0)=\|{\cal B}H\|^2 .
\]
\(F\) 为整函数，因为权只在有限个边标号上。
实 \(t\) 时 \(F(t)\ge0\)。对所有实 \(t\) 及整数 \(j\ge2\)，
\[
                     |F^{(j)}(t)|\le 3 R_0^2 .
\]
确实，块对角项在导数中全部消失。其余块只在共面边上，
每项带 \(|l_e-l_{e'}|^j\le|l_e-l_{e'}|^2\)。
按 [CUT (N13)](CUT.md) 的同一绝对值求和，整步项至多 \(2p_0^2\)，
半步四对至多 \(2\sqrt3\,p_0 q_0\)，\(p_0,q_0\) 分别为空间与时间分量的二范数。
和至多 \(3(p_0^2+q_0^2)\)。报告势在此完全不出现。
实轴非负及二阶导数上端给 \(|F'(0)|\le \sqrt{6E_0}\,R_0\)，
只需在二次 Taylor 上端的极小点使用非负性。

现在 \(F(-i\eta)=\langle b^2 Z,W Z\rangle\)。利用 \(0<\eta\le1/8\) 得
\[
 \Re F(-i\eta)\ge E_0-2\eta^2 R_0^2,\qquad
 |\Im F(-i\eta)|\le \sqrt6\eta R_0\sqrt{E_0}+\eta^3 R_0^2 .
\]
两项余量分别来自 \(3(\cosh\eta-1)\) 与 \(3(\sinh\eta-\eta)\)。
因此
\[
 \Re\big[\bar z\langle b^2 Z,(W+z^2)Z\rangle\big]
       \ge \frac{\xi}{3}(E_0+|z|^2 R_0^2).
\]
具体地，对混合项用
\(\sqrt6\,\eta |\omega|R_0\sqrt{E_0}
 \le(\sqrt6/4)\xi(E_0+\omega^2 R_0^2)\)，
\(2\eta^2=\xi^2/2\)，
\(|\omega|\eta^3\le \xi(\xi^2+\omega^2)/64\)。
左边绝对值至多
\(|z|\,|\langle Z,Df_0\rangle|\le |z|^2\|f_0\|^2/\xi\)，
因为 \(b=1\) 在源支撑上，且 \(x/|x+z^2|\le|z|/\xi\) 对 \(x\ge0\) 成立。
后者由 \(\Re[\bar z(x+z^2)]=\xi(x+|z|^2)\) 直接得到。
由 \(b=e^{\eta d/a}\) 在目标支撑上，配对 \(\langle Dg_0,Z\rangle\)
即得 (N58)。预解式有界，故适用于任意两片的平方可积输入，允许实向量值。

## 4　带指数小误差的平方检验

取 \(\lambda=\xi/a,\ L=d/4,\ \ell_d=\lambda L=d/(16a)\)。
用三角权
\[
 h_L(t)=\frac2L(1-|t|/L)_+,\qquad
 \psi_L(x)=\int_0^\infty h_L(t)\cos(t\sqrt x)\,dt
          =\left[\frac{\sin(L\sqrt x/2)}{L\sqrt x/2}\right]^2 .
\]
对同一后验上的任意两片有
\[
 \boxed{\quad
 |\langle g_0,(I-\psi_L(Y)) f_0\rangle|
     \le \frac{4\sqrt3\,e^{-\ell_d}}{\ell_d^2}\|f_0\|\|g_0\| .
 \quad}                                                            \tag{N59}
\]
令 \(k(t)={\bf1}_{t\ge0}e^{-\lambda t}
        \langle g_0,(1-\cos(t\sqrt Y))f_0\rangle\)。
其 Fourier 变换在频率 \(w\) 等于
\((\lambda+iw)^{-1}\langle g_0,Y(Y+(\lambda+iw)^2)^{-1} f_0\rangle\)。
在 (N58) 代 \(z=a(\lambda+iw)\)，可得变换模长至多
\(\sqrt3 e^{-\eta d/a}\|f_0\|\|g_0\|/\lambda\)。
而 \(e^{\lambda t}h_L(t)\) 的 Fourier 变换为
\(2[\sin((w+i\lambda)L/2)/((w+i\lambda)L/2)]^2\)，
模长不超过 \(8 e^{\lambda L}/[L^2(w^2+\lambda^2)]\)。
将两者配对并除以 \(2\pi\)，即得 (N59)。

对 \(x\ge0\) 有
\[
                   0\le\psi_L(x)\le(1+L^2 x/12)^{-1}.
\]
确实对 \(0<u<\pi\)，
\((1-u^2/3)\sin u-u\cos u\) 的导数为 \(u(\sin u-u\cos u)/3\ge0\)，
故 \(\sin u/u\le e^{-u^2/6}\)。
对 \(u\ge\pi\) 直接用 \(1/u^2\le (1+u^2/3)^{-1}\)。
取本页第 2 节的 \(f,g\)，\(d=s/2\)，在 (N59) 对报告平均并用 Cauchy，
\[
           b\le\sqrt b\,\left[\sqrt{V_3{\cal D}_{s,R}(A)}
                             +4\sqrt3\,e^{-\ell}\ell^{-2}\sqrt p\right].
\]
由 (N57) 即证 (N56)，\(b=0\) 时直接使用 (N57)。

## 5　非阿贝尔更新及传回物理表

对紧无中心非零李代数，在锚边保留原后验扩散，其余边使用
[POSTERIOR 第 4 节](POSTERIOR.md) 的 \(M_\eta\) 局部面矩阵，
记合成生成元为 \(B_y\)。取 \(0<\eta\le1,\ t=T_s/a^2\ge1\)。
由该页与 [DYNAMICS (N9)](DYNAMICS.md) 的一致算子范数比较，
\[
 \left|\sqrt{{\cal D}_{s,R}(B)}-\sqrt{{\cal D}_{s,R}(A)}\right|
       \le C_G\eta\sqrt{\frac{3(1+h\log R)}{2a^3}}.                 \tag{N60}
\]
因此 \(R=a^{-8},\ \eta=a^2\) 已使误差消失。所有非锚边均由相邻三个以上实际面环的
两基点差构成局部度量。该比较在 \(U(1)\) 上退化，因所有这些差均为零。
(N56) 本身只依赖局部性，因而对阿贝尔组也适用，它没有给出低温下降。

在 [PAIR (N52)](PAIR.md) 的同一十月提取和 \(V_3=(2^{23}s)^3\) 上，
取固定偶数 \(s\ge4\)。
令 \(\underline{\cal D}(s)=\liminf_{p,N\to\infty}{\cal D}_{s,a^{-8}}\)，
可用 \(A_y\) 或 (N60) 的 \(B_y\)。则
\[
 \boxed{\quad
  s^3\underline{\cal D}(s)\le 2^{-69}\log2
    \quad\Longrightarrow\quad
      \Delta_\xi\ge3/(2^{19}s)\quad\text{对全部指定支撑相} .
 \quad}                                                            \tag{N61}
\]
同样给无限空间 \(s^4p(s)\) 上端，见 (N53)。
在使用 (N61) 时，先固定 \(s\) 取原联合限序，随后才允许选择不同的 \(s\)。
(N56)–(N60) 本身不借用十月的连续极限。当前还未在其真实参数上证明
\(\underline{\cal D}(s)=o(s^{-3})\) 或取得 (N61) 所需的一次有限阈值。
