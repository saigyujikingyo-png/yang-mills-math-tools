# 原峰完整纵矩的条件热方差界

2026-12-30。沿 [#314 修订 C1–C5](../physical-farangle314/Cut.md)、[B1–B7](../physical-farangle314/Angle.md)、[#313 E1](../physical-plateau313/Exponential.md) 和 [#302 下穿 (13)–(14)](../physical-peakturn302/Heat.md)。同一四维各向同性纯基本表示 \(SU(2)\) Wilson 历史。普通 S1 的条件推导。

## 结果

先固定充分大的 \(m\)，再取任意充分晚的 [A277.9](../physical-peakrelay277/README.md) 峰。令 \(h_n=X+O(1)\) 为平台，\(a=\max\lambda_i(1)\) 为短立方首指数，\(T\sim m\log X\)，\(Ta=\log X+O_m(1)\)。写
\[
 Z(Y,x)=\sum_i e^{Y\lambda_i(x)}=\sum_l e^{x\mu_l(Y)},\qquad
 L=\log Z,\qquad M(Y,x)=\sum_l k_l^2e^{x\mu_l(Y)} .
\]
两根旁观边固定为一，\(k_l\) 为长边 \(Y\) 的真实整数。下文 \(p_1\) 对应 \((Y,x)=(T,1)\)，\(C_\perp=L_{xx}(T,1)\)。令
\[
      V=C_\perp-(E_{p_1}\mu)^2.
\]
则有
\[
 \boxed{\displaystyle
 E_{p_1} k^2\le C_m T^4 (T+V) .}                                    \tag{P1}
\]
在 #302 (13) 指定的下穿峰，(14) 后的严格余量给 \(V\ge c_mT\)，可以把右边写为 \(C'_m T^4 V\)。这扣掉了平台同峰头混合产生的二次项。若 \(V=O_m(T)\)，完整矩从 \(O_m(T^6)\) 降到 \(O_m(T^5)\)。例如沿子列仅一份普通首根趋于 \(1/m\)，其余保持固定间隔时成立。若 \(V=o(T^2)\)，得 \(E k^2=o(T^6)\)。允许峰头内部碰撞，尚未证明每只原峰均有 \(V=o(T^2)\)，更未得到一般 \(O(T^3)\)。[矩形折返的限制](Folds.md) 给出在真实下穿峰成立的障碍和移到右侧后的一条闭合条件。[归一剖面 G1](Profile.md) 进一步证明，若去平台的无缝迹极限只有两种指数斜率，即使 \(V\asymp T^2\)，也有 \(E k^2=o(T^6)\)。

## 1　先把带权热迹沿长边插值

固定 \(x=1\)，简写 \(M(Y)=M(Y,1)\)。设 \(Y_-=T-u,\ Y_+=T+v\)，其中 \(u,v>0,\ u+v=o(T)\)。只要 \(M(T)\ge1\)，有
\[
 M(T)\le \exp(Cuv/T)
    M(Y_-)^{v/(u+v)}M(Y_+)^{u/(u+v)} .                             \tag{P2}
\]
保留权 \(k^2\) 全程非负，是下面选择相距很不相同的两个端点的依据。

证明沿 [#313 U3](../physical-plateau313/Return.md) 取 \(N=2\lceil T\rceil\)，长边 \(T(1+z)\)。在每个有限平移群的各角色行分别作 U3。U3 原文叙述平凡角色，证明中总行行列式是各角色行的乘积，故非平凡行同样在统一复盘有一致算子范数及一、二阶 Cauchy 界，[#308 Transfer §3](../physical-rootmarks308/Transfer.md) 也明确保各角色。取模数 \(Q\)，按纵角色余数 \(\xi\) 的最小绝对代表平方 \(|\xi|_Q^2\) 复制该行算子，再取有限直和 \(B(z)\)。复制不改变算子范数上端，实径正紧算子的非零谱按复制重数正好是 \(e^{\mu_l/N}\)。记其 \(N\) 次迹为 \(M_Q\)。由 [#310 A1](../physical-longangle310/Axis.md) 的半时二阶界，
\[
 \operatorname{Tr} B(0)^{N/2}\le\sum_l k_l^2 e^{\mu_l(T)/2}\le e^{CT}.
\]
按逐次整除的模数列 \(M_Q(Y)\uparrow M(Y)\)。充分大 \(Q\) 有 \(M_Q(T)\ge1/2\)。用 [#313 N4 的 Jensen 证明](../physical-plateau313/Operator.md)，得
\[
 \log M_Q(T(1+z))\ge\log M_Q(T)+b_Q z-CTz^2 .
\]
确切地，右边线性项在取对数前由
\(\operatorname{Tr} B(0)^{N-1}B'(0)/M_Q(T)\) 给出。以 Hölder 控制
\(\operatorname{Tr}B(0)^{N-1}/M_Q(T)\le(e^{CT}/M_Q(T))^{2/N}\)
即得共同常数。分别代 \(-u/T,v/T\)，按 P2 的权消去 \(b_Q\)，再放开模数即证。未对依赖 \(Y\) 的原场本征向量求导。

## 2　整数长边的二阶读数

以下 \(Y\) 为整数，\(|Y-T|\le 2\sqrt T\)。在 #314 B2–3、C4 取
\[
 j=Y,\quad q=Y+\delta,\quad
 c=Y/\sqrt{q^2-\delta^2},\quad S=cq,\qquad 0<\delta<1/8 .
\]
在 \(w=\pm\delta\)，普通第一分量 \(s=Yq/(q^2-\delta^2)\)，\(R_0=Y\)。正端读角 \(\theta=\delta/(q^2-\delta^2)\)。负端两偏移为 \(t=-2s\delta\)、\(h=-Y\delta/(q^2-\delta^2)\)，第二列竖坐标为 \(Y'=Y+th/s\)。记 \(Z_0=Z(S,c)\)，\(J=Z(Y,s)/Z_0\)。由**修订** C1 的两个次序三线插值，
\[
 F_q(-\delta)\le
 R/Z_0,\qquad R=\sqrt{Z(Y'-h,s+t)Z(Y'+h,s-t)}.
\]
若在 \(|w|\le\delta\) 有 \(|F_q''(w)|\le D_Y\)，则 B4 和二阶差给
\[
 J(1-\chi_{Y,s}(\theta))\le
 (J-1)+(R/Z_0-1)+[D_Y+C e^{-bT}]\delta^2 .
\]
在 \(\delta\downarrow0\) 只对固定形状表取极限。左侧除以 \(\delta^2\) 后，非负项 Fatou 给 \(2\pi^2 M(Y)/(Y^4 Z(Y,1))\) 的下端。右边两个普通比值的一次项都为零，得到
\[
 \frac{2\pi^2 M(Y)}{Y^4 Z(Y,1)}
 \le 2L_{xx}-\frac{2}{Y}L_{xY}+\frac{1}{2Y^2}L_{YY}
       +\frac{L_x}{Y^2}+\frac{L_Y}{Y}+D_Y+C e^{-bT}.                \tag{P3}
\]
导数全部在 \((Y,1)\)。例如 \(s-c=\delta^2/(2Y^2)+o(\delta^2)\)，
\(Y-S=-\delta^2/(2Y)+o(\delta^2)\)，
\(Y'-S=3\delta^2/(2Y)+o(\delta^2)\)。负端对数的二次型正好是 \(\tfrac12(2,-1/Y)\nabla^2L(2,-1/Y)^t\)。这里的 \(D_Y\) 可先取对充分小 \(\delta\) 的统一界。B7 总给 \(D_Y\le C/T\)。

## 3　左端必须扣平台

取 \(Y_-= \lfloor T-\sqrt T\rfloor\)。下面证明
\[
                    M(Y_-)\le C_m T^6 e^{aY_-}.                  \tag{P4}
\]
单用 C5 会把 \(e^{aY_-}\) 换成数量级为 \(X\) 的分母，相差指数于 \(\sqrt T\) 的因子。

先记 \(A(x)=\max_i\lambda_i(x)\)。在一的固定小邻域内 \(A(x)\ge 1/(3m)\)，且一致 Lipschitz。对 \(Y_1\asymp T\)，有
\[
                |Z(Y_1,x)-h_n|\le C_m e^{Y_1 A(x)}.              \tag{P5}
\]
这由 A277.2 给 \(Z(1,x)-h_n,\ Z_Y(1,x),\ Z_{YY}(1,x)\) 有界，再以 \(Z_{YY}(t,x)\le C e^{(t-1)A(x)}\) 积分两次。P5 对 \(|Y_1-Y_-|\le 3,\ |x-1|\le 3/T\) 的右端为 \(C_m e^{aY_-}\)。沿各轴分别用凸割线和正谱中心二差，实一阶、二阶导的上端只需按短轴次数补 \(T\) 的幂。混合项也一样。具体把两变量归一成 \(Y_1-Y_-,T(x-1)\)，每次只复化其中一个，二阶导的复模由实部处的正谱二阶导上控，沿竖线积分两次给去平台函数的同阶界。再用 [#314 Squares 末段](../physical-farangle314/Squares.md) 的两向 Chebyshev 论证与 Cauchy 取混合导。于是 P3 中的普通对数导数项之和至多
\(C_m T^2 e^{aY_-}/Z(Y_-,1)\)。

为处理 \(D_{Y_-}\)，在 B5 的盘上用
\[
                   f(w)=F_q(w)-h_n/Z_0 .
\]
由 P5，\(Z_0\asymp X\)。B5 给 \(|f(w)|\le C e^{C|w|^2/T}\)。在所有实节点 \(w=r+\delta,\ |r|\le\rho T\)，B3 还给
\[
 |f(r+\delta)|\le C_m\frac{e^{aY_-}}{Z_0}e^{C_m r^2/T}.          \tag{P6}
\]
确实短热时间 \(s_r=1+O(1/T+r^2/T^2)\)，长边 \(R_r=Y_-+O(1+r^2/T)\)。取固定 \(\rho\) 足够小，P5 上端至多 \(C_m e^{aY_-+C_m r^2/T}\)。#313 E1 在 \(R_r\) 给出不少于 \(h_n(1-e^{-\sigma T})\) 份真全零、\(|\mu_l|\le e^{-\sigma T}\) 的根。它们在 \(s_r\) 的无缝权至少 \(h_n(1-Ce^{-\sigma T})\)，带缝时完全不变。故带缝值减 \(h_n\) 的绝对值至多 \(3|Z(R_r,s_r)-h_n|+C h_n e^{-\sigma T}\)。用 \(h_n e^{-\sigma T}\ll e^{aY_-}\) 即得。这里只扣实际普通节点上的公共全零质量，未在任意斜口假设它存在。

对 \(f(w)e^{-A w^2/T}\operatorname{sinc}(w/16)^8\) 用 [#314 B12 前的留数式](../physical-farangle314/Angle.md)。固定 \(A\) 大过两处增长常数，再取小固定 \(d\)，围道取 \(\Re w=\delta\pm(\lfloor dT\rfloor+1/2),\ \Im w=\pm dT\)。复盘界使 \(|w|\le1\) 内的插值余项为 \(O(e^{-b'T})\)。节点和由 P6 和可和的八次因子上控为 \(C_m e^{aY_-}/Z_0\)。除去阻尼后在 \(|w|\le1\) 仍有同一界，因 \(e^{-b'T}\ll e^{aY_-}/Z_0\)。Cauchy 得
\[
                         D_{Y_-}\le C_m e^{aY_-}/Z_0 .
\]
代回 P3 即证 P4。这一步只对固定缝形变取复参数。

## 4　右端只剩峰头内部的方差

取 \(Y_+=\lceil T+4m\log T\rceil\)。有
\[
                  M(Y_+)\le C_m T^4 e^{aY_+}(T+V).              \tag{P7}
\]
沿 [#302 (14)](../physical-peakturn302/Heat.md) 的子列论证，先固定趋于 \(1/m\) 的全部 \(d\) 份普通根，其余保固定间隔。用同一 \(H(0),J_0=H'(0),K_0=H''(0)\) 表示该簇关于 \(x\) 的二阶导。对 \(t=T,Y_+\) 同时有
\[
 Z(t,x)=h_n+\operatorname{Tr} e^{t H(x-1)}
             +\text{余项},
\]
这里只在 \(x=1\) 读函数及前两阶导，余项相对 \(e^{ta}\) 指数小。确切依据为 [#302 L2](../physical-peakturn302/Negative.md) 的固定小盘和 PK11 在中心的四阶配对。首簇选取与 \(t\) 无关，\(d\) 和矩阵系数一致有界。写
\[
 \sigma_t=e^{t H(0)}/\operatorname{Tr}e^{t H(0)},\qquad
 W_t=\min_{r\in\mathbb R}\int_0^1
 \operatorname{Tr}\{\sigma_t^z(J_0-rI)\sigma_t^{1-z}(J_0-rI)\}\,dz .
\]
最优 \(r=\operatorname{Tr}\sigma_t J_0\)。首簇的对数二阶导为 \(t^2W_t+t\operatorname{Tr}\sigma_t K_0\)。在 \(T\) 首簇比重 \(1/2+O(e^{-cT})\)，故
\[
                   2V=T^2W_T+T\operatorname{Tr}\sigma_T K_0
                                   +O(e^{-c'T}).                \tag{P8}
\]
在 \(Y_+\) 平台比重至多 \(C_m T^{-3}\)，因为 \(a\to 1/m\) 且 \(Ta=\log X+O_m(1)\)。混合方差只付 \(O_m(T^{-1})\)。此外
\[
                         W_{Y_+}\le d\,W_T .
\]
在同一 \(H(0)\) 对角基逐份有 \((\sigma_{Y_+})_i\le d(\sigma_T)_i\)，直接用首值 \(a\) 比较两个分母即得。每对指标的积分权 \(\int_0^1 p_i^z p_j^{1-z}dz\) 正齐次且逐坐标非减。在 \(Y_+\) 取 \(T\) 的最优 \(r\)，连同非对角元逐项比较便证。故 \(L_{xx}(Y_+,1)\le C_m(T+V)\)。若不加下穿符号，也有 \(V\ge -O(e^{-cT})\)，见下段。其余 P3 项用普通形状界 \(|L_{xY}|\le CT,\ |L_x|\le CT,\ |L_Y|+L_{YY}\le C\) 和 B7 即够。P5、\(Z(Y_+,1)\asymp_m e^{aY_+}\) 给 P7。任何违反统一常数的列都能取上述子列，故 P7 有原量词。

无需 #302 (13) 取得 \(V\) 的近非负性。由 E1 在 \(T\) 的真平台抽取 \(\lfloor h_n(1-e^{-\sigma T})\rfloor\) 份，其热权占 \(1/2+O(e^{-cT})\)，一阶、二阶矩贡献均指数小。在其余部分用 Cauchy 给 \(E\mu^2\ge 2(E\mu)^2-O(e^{-c'T})\)，因此 \(V\ge-O(e^{-c'T})\)。

## 5　结算

P2 的 \(u\asymp \sqrt T,\ v=4m\log T+O(1)\)，故 \(uv/T=o(1)\) 且 \(\gamma=v/(u+v)=O_m(\log T/\sqrt T)\)。指数 \(aY_\pm\) 的加权平均恰为 \(aT\)。代 P4、P7 得
\[
 e^{-aT}M(T)\le C_m T^4(T+V)
       \left(\frac{T^2}{T+V}\right)^\gamma
     \le C'_m T^4(T+V).
\]
若 \(M(T)<1\) 则原结论直接成立。用 \(Z(T,1)\asymp_m e^{aT}\) 即得 P1。

P1 还可和 B1 的截断拼接。在 \(V=O_m(T)\) 的分支，
\(E[k^2/(1+\log^2(2+|k|))]\le C_mT^3\)，超过指数截断才需要这两次对数。P1 的输入未引入 B14 的半时压强假设。

**物理次序和复算。** 所有热迹保留概率 Haar、真实时间键、完整 Gauss 迹、整数重数、通量、实际四体积的共同减法与指定支撑相。先定原格有限物理前缀、相容分母及偶步，加细扩盒后才用实表、复盘、有限角色取尽和长边极限。各层均只用自身两端，未将原格服从不同半时压强假设的盒混合。原峰取限顺序先 \(m\) 固定再取晚层。未验证普通 S1、排除近零堆积或证明指定相正隙。本目录运行以下命令可复核有限代数。仅用 Python 标准库，不写文件。

~~~sh
python3 -IB tilt.py
~~~

复算包括 1,350 组多层铺砌，20 个按商格直接收缩后和层矩阵相核的同一局部张量，F5 的独立非负大块反号、严格正定自旋键的余段反号各一组。另有 1,566 个 P3 二次型、162 个 P2 有限标记权的标量对照、2,268 个 F1/F3 有理二次型、99 个 P8 双指标积分权和 81 个 G1 有限支撑恒等式。P2、P8 的数值对照用浮点，其余列出的数值比较和几何检验用整数或有理算术。有限实验不核验无限维解析算子、原场前件与共同极限。
