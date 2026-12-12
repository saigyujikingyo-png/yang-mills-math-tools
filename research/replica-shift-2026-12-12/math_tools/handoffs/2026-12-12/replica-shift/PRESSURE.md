# 两个矩形的相对压力与同一局部读数

固定一个裸的四维各向同性 Wilson 格，全部 Gauss 投影、普通周期和全热迹。时间轴切换时保留同一裸测度，不重新指定真空。下式 \(R/a\) 为四的倍数，\(h=R/2\)。主控的 [PRESSURE (P1)–(P8)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/dual-innovation60/PRESSURE.md) 已收录四平移及真空项。这里给出同一普通矩形内部的另一种上端，并把它化为正的后验余量。

## 四个精确字符

取 \(F(u,v)=\log{\cal Z}(u,v,R,R)=u\lambda_v+S_v(u)\)，其中 \(\lambda_v\) 为以第一轴作时间的对数 Perron 值除以格距，\(S_v\) 用该值归一。记
\[
 H_R(t)=S_R(t)-S_R(R),\quad
 A=2S_R(h)-S_R(R),\quad B=2S_h(R)-S_h(2R),\quad D=A-B .
\]
同一裸作用下 \(D=F(h,2R)-F(R,R)\)。在第一项的矩形上以 \(x\) 为长 \(h\) 的时间，插入 \(y\) 移 \(jh\) 的算子，记裸迹 \(C_j\)，\(0\le j<4\)。\(Z=\exp F(R,R)\)。时间缝上实格换基给
\(C_1=C_3={\cal Z}_\diamond,\ C_2=uZ,\ 0<u\le1\)。
例如半圈的两生成元 \((h,R),(0,2R)\) 也可取 \((h,R),(R,0)\)，此时沿 \(y\) 正好读到原立方体上的半移。沿对角正转移做半移比较给 \({\cal Z}_\diamond\ge Z\)。用 \(-1\) 字符的热概率 \(p_2=(C_0-C_1+C_2-C_3)/(4C_0)\)，有
\[
 e^\Gamma=\frac{e^D(1-4p_2)+u}2,\qquad
 0\le\Gamma\le\log[(e^D+u)/2]\le D .                               \tag{72}
\]
四项包含全部中心类型。若只测字符的某一部分，须重新证明两次换轴。

写 \(\Delta_v(t)=S_v(t)-S_v(2t)\)。从 \(F(R,h)=F(h,R)\) 逐项扣真空得
\[
 \begin{split}
 D&=H_R(h)-\Delta_h(R)+R(\lambda_h-\lambda_R/2),\\
 R(\lambda_h-\lambda_R/2)
 &=\lim_{L\to\infty}{R\over 2L}\,[2F(h,L)-F(R,L)]\ \ge0,\\
 D&=2H_R(h)-\Delta_h(R)+
          \sum_{j\ge0}(\Delta_R(2^jR)-\Delta_h(2^jR)).
 \end{split}                                                       \tag{73}
\]
不等式用同一空间截面正热迹满足 \(\operatorname{Tr}K^2\le(\operatorname{Tr}K)^2\)。最后一行先固定裸格，紧正核 Perron 唯一，故两列各自望远镜求和。若先取格距极限则这一步需要独立尾界。固定的共同常数热简并在 \(D\) 中抵消，横截面改变产生的真空差保留。

## 一个矩形内部的后验差

在 \(C_0\) 这一个普通矩形取 \(x=0,h/2\) 两张完整片 \(X,X'\)，和 \(y=0,R\) 两张完整片 \(Y,Y'\)。相对各自法向只读切向链接。令
\[
 L=h(2\lambda_R-\lambda_{2R})\ge0 .
\]
沿长为 \(w\) 的第一轴看 \(2F(w,R)\ge F(w,2R)\)，除以 \(w\) 再令 \(w\to\infty\) 即证。

若周期为 \(T\)，以真 Perron 归一的弧核为 \(K_b\)，\(\pi=K_T(x,x)/e^{S(T)}\)，令
\(h_b=E\log(K_b/\sqrt{\pi\pi'})\)，期望用两弧乘积的真实律。用
\(\sqrt{\pi}K_{T-b}\sqrt{\pi'}\) 作质量至多一的相对熵参照，得 \(S(T)\le h_b\)。点态正核 Cauchy 和边缘 Jensen 给 \(h_b\le S(b)\)。因此
\[
 I_X=I(X;X')\ge S_{2R}(h)=S_R(R)+D+L,\qquad
 I_Y=I(Y;Y')\le B .
\]
这里 \(I=2h_{T/2}-S(T)\)。代入 \(B=S_R(R)+2H_R(h)-D\)，得到
\[
                   2D+L\le2H_R(h)+I_X-I_Y .                         \tag{74}
\]
左边的 \(L\) 是合法的正扣除项。先验上不能同时令 \(I_X,I_Y\) 各自变小。

任取 \(P\) 只读 \(X\cap Y\)，\(Q\) 只读 \(X'\cap Y'\)，可读全 \(z,w\) 平面上的共同切向边。以确定性读数说明，有
\[
 I_X-I_Y\le I_X-I(P;Q)
    =I(X;X'\mid P)+I(P;X'\mid Q)=:{\cal E}(P,Q).                     \tag{75}
\]
两项均横跨 \(h/2\)，不取相交片之间的裸互信息。若增厚两条 \(y\) 带到共同半宽 \(0\le b<R/2\)，\(P,Q\) 仍分别只读 \(X,X'\) 在相应带内的部分。两条真实补弧各长 \(R-2b\)，故 [两带比较 (18)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/innovations60/DRIFT.md) 给
\[
 2D+L\le2H_R(h)+2[S_h(R-2b)-S_h(R)]+{\cal E}(P,Q).                   \tag{76}
\]
两个读数要在同一个普通矩形上给出。宽带误差是横截面 \(h,R,R\) 上的差。两个零宽读数若只取常量，则还得支付整个 \(I_X\)。

## 用原弧独立重抽读出

写 \(\mu=\pi_X\otimes\pi_X,\ r=d\mu_{XX'}/d\mu\)，即 \(r=K_{h/2}^2/(e^{S_{2R}(h)}\pi_X\pi_X')\)，上标 2 为逐点平方。取 \(r_0=E_\mu[r\mid P,Q]\)。则
\[
 \begin{split}
 {\cal E}(P,Q)
 &=D_{\rm KL}(\mu_{XX'}\Vert r_0\mu)\\
 &\le\log\left(1+\int{(r-r_0)^2\over r_0}\,d\mu\right).
 \end{split}                                                       \tag{77}
\]
等号由 \(r_0\) 正好是读数联合律对各读数边缘之积的密度给出。右端在真实两片律下对 \(r/r_0\) 用 Jensen。任一已归一正的替代密度 \(q(P,Q)\) 也可用 \(D_{\rm KL}(\mu_{XX'}\Vert q\mu)\) 作上端，额外代价是 \(D_{\rm KL}(r_0\mu\Vert q\mu)\)。有限格正核没有零分母，但做统一上端时必须付稀有分母。每格先验证 (77)，不能用均值近似后将零单元丢去。

也可在 \(P,Q\) 已给定时，按原边缘独立重抽两张片的剩余部分。此处原边缘为对应完整片的 \(\pi_X\)，不保留两个真实补弧间的相关。得到的联合律恰为 \(r_0\mu\)。对数似然用两份完整半弧的核，同根短扫的交乘不直接给其无偏值。

若 \(H_R(h)=o(R)\)，(75) 的真实余量为 \(o(R)\)，即有 \(\Gamma=o(R)\)。增厚时另付 (76) 的短弧差。代入主控 (P6) 仍需 \(H_R(C\log R)\) 的实际幂上端。若仅知 \(H_R(C\log R)\le R^{\delta+o(1)}\) 且 \(1\le\delta<3\)，不能由单调性删去 (74) 的 \(H_R(h)\)。这些前提均尚未由原四维格族证得。
