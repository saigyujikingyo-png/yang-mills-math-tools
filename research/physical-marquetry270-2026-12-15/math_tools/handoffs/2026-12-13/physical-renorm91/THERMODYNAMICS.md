# 四维原 Wilson 热表的小尺度公式

本页汇总本轮较强的纸面结论。采用十月原 \(G.\mathrm{Simple}\) 与 Wilson 表示。\(P\) 是原 \(N,p\to\infty\) 联合极限的普通相对压强，减去同裸参数的全无限体积格点密度。\(S\) 为按最高特征值归一的普通对数迹，保留完整 Gauss 和全部重数，\(H\) 为热谱 Shannon 熵。无位移下标表示 \(h=0\)。具体限序和跨历史常数见 [SCALING](SCALING.md)。

## 1　定形主项

写 \(D=\dim G,\ \chi=\mathbf 1_{D=3},\ X\downarrow0\)，
\[
      L(X)=\tfrac D2\log(1+\log(1/X))
              +\chi\log(1+\log(1+\log(1/X)))+\Lambda_G .
\]
\(\Lambda_G\) 采用 [SHAPE (A2)](SHAPE.md) 的显式颜色归一和群常数。有限正倍率 \(\mathbf b=(r,\mathbf a),\,
 \mathbf a=(a_1,a_2,a_3),\ V_s=\prod_i a_i,\ V_b=rV_s\)。令
\[
 \begin{split}
  F_{\mathbf a}(r)&=-2\sum_{j\in\mathbb Z^3\setminus\{0\}}
                         \log(1-e^{-2\pi r|j/\mathbf a|}),\\
  f_{\mathbf a}(r)&=\tfrac D2\log V_s-\tfrac{3D}{2}\log r+D F_{\mathbf a}(r),\\
  P_\infty^*(\mathbf a)&=\frac D{\pi^2}
           \sum_{\ell\in\mathbb Z^3\setminus\{0\}}|\mathbf a\ell|^{-4},\\
  G(\mathbf b)&=f_{\mathbf a}(r)+rV_s P_\infty^*(\mathbf a).
 \end{split}
\]
向量乘除均逐分量。\(G(\mathbf b)\) 对四轴对称且共同缩放不变，见 [RECTANGULAR](RECTANGULAR.md)。有
\[
 \boxed{\begin{aligned}
       X^4 V_b P(X\mathbf b)&=L(X)+G(\mathbf b)+o(1),\\
       X^4 P(\infty,X\mathbf a)&= P_\infty^*(\mathbf a)+o(1),\\
       S(rX;X\mathbf a)&=L(X)+f_{\mathbf a}(r)+o(1),\\
       H(rX;X\mathbf a)&=L(X)+f_{\mathbf a}(r)-r f'_{\mathbf a}(r)+o(1).
 \end{aligned}}                                                    \tag{T1}
\]
对正紧形状一致。有限空间两式的误差可取任意固定阶的时间倍率 \(r\) 导数。若 \(b_i\) 可取无穷，且至少一轴无穷，则
\[
 \boxed{\displaystyle
      X^4 P(X\mathbf b)=
          \frac D{\pi^2}\sum_{\substack{\ell\in\mathbb Z^4\setminus\{0\}\\
                                 \ell_i=0\ {\rm 若}\ b_i=\infty}}
        \left(\sum_{i:\ b_i<\infty} b_i^2\ell_i^2\right)^{-2}
                             +o(1).}                               \tag{T2}
\]
对所有 \(b_i\ge1\) 且至少一个 \(b_i=\infty\) 一致。这给
\[
            \lim_{t\downarrow0} t^4 p_0(t)
               =\frac{D\pi^2}{45},\qquad
            \sup_{0<t\le1}t^4 P(\infty,t,t,t)<\infty .             \tag{T3}
\]
第一式使用 \(2\zeta(4)=\pi^4/45\)。按 (R1)，所有无量纲公式对真实裸位移 \(h\) 用 \(X\mapsto Xe^{-h/c_G}\) 即可，条件为新 \(X\to0\)。其中 (T3) 的第一式允许 \(h,t\) 任意联合变化而 \(te^{-h/c_G}\to0\)。

## 2　绝对压强由四轴同时缩短确定

先令 \(b_i=1/k_i\)，\(k_i\) 为固定正整数，\(K=\prod_i k_i\)。取 [MULTI](MULTI.md) 的真实原周期、裸位移和辅助层。在 (E13) 左端，减同一裸参数的无限体积密度不会改动差值，因为格点体积比恰为 \(1/K\)。固定 \(X,h\) 后令 \(N\to\infty\)，由 (R1) 和锚点修正，每个物理长度乘 \(X/R\)，压强相反换单位，四体积乘压强不变。右端按 (E2)，\(B_n\) 完全消去。故
\[
 X^4 V_b P(X\mathbf b)-K^{-1}X^4P(X\mathbf1)
   =(1-K^{-1})L(X)+G(\mathbf b)-K^{-1}G(\mathbf1)+o(1).           \tag{T4}
\]
右侧无需单独对固定 \(h\) 的中间层参数取极限，因 (E2) 的误差在足够大 \(N\) 上一致。

特别 \(k_i=2\) 全部相同，置
\(D_0(X)=X^4P(X\mathbf1)-L(X)-G(\mathbf1)\)。因 \(G(\mathbf1/2)=G(\mathbf1)\)，\(L(X/2)-L(X)\to0\)，有
\[
                    D_0(X/2)=2^{-4}D_0(X)+o(1).
\]
固定任意误差门槛，取 \(X_0\) 小使余项在 \(X\le X_0\) 内都小于门槛。从 \([X_0/2,X_0]\) 的有界值向下迭代，几何和有界，初值贡献趋零。令门槛趋零即得 \(D_0(X)=o(1)\)。代回 (T4) 证明首式对全部倒整数倍率成立。任意正有理 \(\mathbf b\) 可写成共同因子 \(M_0>0\) 乘倒整数四元组，且 \(L(M_0X)-L(X)=o(1)\)。因而结论在有理点稠密成立。

对于
\(A_X(\mathbf b)= X^4V_bP(X\mathbf b)-L(X)\)，固定其他轴时，它关于剩余一轴是热谱对数和加线性项，故为凸函数。对任意正紧矩形，用稍大有理端点盒的顶点值逐轴插值得统一上界。下界可用该紧矩形左下方的一点有理内点 \(q\)，使每一 \(q_i\) 都严格介于大盒左端与原紧矩形最小值之间。将 \(A_X(q)\) 在左端和待估点组成的小盒上插值上估。待估顶点系数有统一正下端，其他顶点已有上界，得一致下界。将此论证用于稍大的紧矩形，逐轴凸性再给原紧矩形上一致 Lipschitz。故由有理点稠密及 \(G\) 连续，得 (T1) 首式局部一致。

## 3　单无限轴的归一

固定正有理 \(\mathbf a\)。首先证明
\[
        S(X;X\mathbf a)\ge L(X)+f_{\mathbf a}(1)-o(1).            \tag{T5}
\]
先对倒整数空间倍率且时间倍率 \(1\) 使用 [MULTI (E17)](MULTI.md) 的密度支配。对径两条完整中间带的联合密度平方根记为 \(H_{\rm obs}\)，按横向相同的辅助 \(W\) 记为 \(H_{\rm aux}\)。记联合密度为 \(H_{\rm obs}^2=p_{\rm good}+p_{\rm bad}\)，其中 \(p_{\rm bad}\) 为被删子律的边缘，积分为 \(o(h^{-C})\)。由 (E17) 及 (E13)，\(H_{\rm obs}\le\sqrt{p_{\rm good}}+\sqrt{p_{\rm bad}}\le(1+o(1))H_{\rm aux}+\sqrt{p_{\rm bad}}\)。末项的 Hilbert–Schmidt 范数为 \(o(h^{-C/2})\)。由 [RECTANGULAR (E3)、(E5)](RECTANGULAR.md) 及 \(H_{\rm aux}=e^{B_{\mathbf a,n}/2}T_{1/2}/\sqrt{Z_{(1,\mathbf a)}}\)，
\[
       \|H_{\rm obs}\|_{\rm op}
                 \le (1+o(1))\exp[-(L(X)+f_{\mathbf a}(1))/2].
\]
取 \(C>D+2\) 足够。这里用非负核的范数单调性。

反向，对原格两段稳态路径用 [SMALL (V4)](SMALL.md)，段长 \(a=O((\log h)^{8-A+o(1)})\)，\(A>P+20\)，(E16) 给方括号为 \(1-o(1)\)。两侧分别经独立读数核后，联合密度平方根的算子范数只能增加。可按 [MOMENTS §2](MOMENTS.md) 的逐对 Cauchy 证明。故
\(\|H_{\rm obs}\|_{\rm op}\ge (1-o(1))e^{-S_N(R)/2}\)。
令 \(N\to\infty\) 得 (T5)。同一论证也适用于任意倒整数时间倍率 \(r\)，只需将 \(1/2\) 换为 \(r/2\)，方括号仍趋一，故
\[
        S(rX;X\mathbf a)\ge L(X)+ f_{\mathbf a}(r)-o(1)
\]
对全部倒整数四元组成立。选任意有理 \(\mathbf a\)，将 \((1,\mathbf a)\) 写成共同因子乘倒整数四元组。因 \(f_{\alpha\mathbf a}(\alpha r)=f_{\mathbf a}(r)\)，即得 (T5)。

由 [PRESSURE (P2)](../../2026-12-12/physical-thermal85/PRESSURE.md) 及第 2 节，对每个固定 \(r>0\) 精确到 \(o(1)\) 有
\[
 S(rX;X\mathbf a)
  =L(X)+f_{\mathbf a}(r)
       +r V_s\,[P_\infty^*(\mathbf a)-X^4P(\infty,X\mathbf a)]
       +o(1).                                                     \tag{T6}
\]
由 (T5)，方括号的下极限非负。对 \(r>1\) 由 \(S(rX)\le S(X)\)，其上极限不超过
\[
                \frac{f_{\mathbf a}(1)-f_{\mathbf a}(r)}{(r-1)V_s}.
\]
令 \(r\to\infty\)，分子仅为 \(O(1+\log r)\)，故方括号趋零。这里没有先在小盒极限中取基态。按每轴压强单调性及 \(P_\infty^*\) 连续，以有理点夹逼并用有限网，推广到全部正实倍率并得正紧集一致。再由 (T6) 得 (T1) 的迹式。

## 4　时间导数与无穷横轴

对任意紧形状序列 \(\mathbf a_X\to\mathbf a\)，考虑右半平面的解析函数
\[
     e^{-L(X)} \sum_\nu e^{-z X E_\nu(X\mathbf a_X)} .
\]
在每个紧集上由相同实部的热迹局部一致有界。已在正实轴趋于 \(\exp f_{\mathbf a}\)。故解析族紧性与恒等定理给全部右半平面局部一致收敛。实正紧集上有正下端，故对数任意固定阶导也一致收敛。用 \(H=S-r\partial_r S\) 得 (T1) 熵式。序列判据给正紧形状上一致性。

在一轴已无限、其余边均至少 \(X\) 时，(T1) 第二式和每轴单调给 \(X^4 P\le C\)。对其余任一边 \(u\ge X\)，将其放开所致的 \(X^4P\) 差由 [PRESSURE (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md) 至多 \(C(X/u)^2\)。因此可先把所有大于 \(M X\) 的边截至 \(M X\)，误差至多 \(3C/M^2\)。在固定截断上用 (T1) 第二式。极限级数对有限或无限倍率的倒数坐标连续，因统一受三维 \(\sum_{\ell\ne0}|\ell|^{-4}\) 控制，且涉及趋无穷方向的非零频次项各自趋零。令 \(M\to\infty\) 得 (T2)、(T3)。

(T1) 的等边和 (T2) 还可直接代入 [UV §4–5](UV.md) 的单调及凸性证明，得任意有限形状的非渐近上端 (U7) 和计数上端，无需调用 UV §2 的互信息证明。绝对压力中的 \(L(X)\) 在四边同时缩小时不可去掉。

本页只取短尺度的热迹、计重谱和压力。任意有限或无限边联合变化时的统一余项见 [UNIFORM](UNIFORM.md)。它没有控制普通热表的低温指数尾，亦没有给实时间局部算子的逐态非零矩阵元。

