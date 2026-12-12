# 让长短两圆围绕原圆平衡

本页上界不使用极限、固定梯度上界或大盒的热迹绝对值。所有核均为[同一转移的整数幂](LAYOUT.md)。记
\[
 \tau=2w+h=R-2b,\quad F(s)=\log Z(s)+\lambda s,\quad
 J_R(2b)=F(R-\tau)+F(R+\tau)-2F(R).
\]
\(J_R\) 与线性项无关。把 \(2b\) 和 \(2R-2b\) 两圆的对径**整片对**分布记作 \(p_-,p_+\)。由[上轮式 (18)](../arc-pressure62/BAND.md) 得
\[
  H_{\rm circ}^2=2-2e^{-J_R(2b)/2}.
\]
同一空间、同一格距下有
\[
 \boxed{\quad
 H_4^2 \le \min\{2,\,4(e^{J_R(2b)/2}-1)\}
       \le 3 H_{\rm circ}^2 .\quad}                                  \tag{7}
\]
此处 \(H_4\) 的两个布局只使用原来的 \(R\) 圆。后一式用 \(y=e^{J_R/2}\)，在 \(y\le3/2\) 时用 \(4(y-1)\)，在 \(y\ge3/2\) 时用 2。

## 证明

不先选能量零点。置 \(C_s=e^{ms}K_s,\ Z_*=e^{mR}Z(R)\)，取
\[
 m=\frac{\log Z(R-\tau)-\log Z(R+\tau)}{2\tau},
 \quad z(s)=\frac{\operatorname{Tr} C_{R+s}}{Z_*}
 =E_{\nu_R}\exp[-s(E-m)] .
\]
于是 \(z(-\tau)=z(\tau)=e^{J_R(2b)/2}\)。在两个空间片的乘积空间，把下列核首先视为向量，只有 \(W\) 视为算子，
\[
  A=C_b/\sqrt{Z_*},\qquad B=C_c/\sqrt{Z_*},\qquad
  W=C_w\otimes C_w,\qquad u=(A+B)/2,\quad d=A-B,\quad
  M=\sqrt{AB},\quad D=(W-I)u .
\]
这里 \(M\) 是逐点几何均值。用 \(s=(z,y),t=(x,z')\) 配对，(1) 给
\(\langle A,WB\rangle=1,\ H_4^2=2-2\langle M,WM\rangle\)。
设 \(e=u-M\)，则 \(0\le e\le |d|/2,\ 4ue\le d^2\)。正算子 \(W\) 给
\[
 \begin{aligned}
 H_4^2
 &=4\langle e,Wu\rangle-2\langle e,We\rangle
                       -\tfrac12\langle d,Wd\rangle\\
 &\le\|d\|^2+2\|d\|\|D\|
 \le \tfrac32\|d\|^2+2\|D\|^2.                                     \tag{8}
 \end{aligned}
\]

最后一步的代价可同时付。核向量 \(A,B\) 在转移本征基的对角上，\(C_s\otimes C_s\) 在该部分的乘子为 \(e^{-2s(E-m)}\)。写 \(x=E-m\) 及
\[
 r=\tanh(w|x|),\quad
 p=\sinh(w|x|)\cosh(h|x|/2),\qquad
 q=\cosh(w|x|)\sinh(h|x|/2).
\]
在 \(\nu_R\) 下，\(\|D\|^2\) 的被积函数恰为 \(4p^2\)，\(\|d\|^2\) 的被积函数为 \(4e^{2wx}\sinh^2(hx/2)\le4(1+r)^2q^2\)。由
\(p\ge rq\) 和 \(4+8r-3(1+r)^2=(1-r)(1+3r)\ge0\)，
\[
 \tfrac34\|d\|^2+\|D\|^2
    \le 4E_{\nu_R}(p+q)^2=z(-\tau)+z(\tau)-2
    =2(e^{J_R(2b)/2}-1).
\]
代入 (8) 得证。若改用 \(m=E_{\nu_R}E\)，两边 \(z\) 都至少一，仍得 \(H_4^2\le2(e^{J_R(2b)}-1)\)。上面的割线平衡省去了这次松弛。逐谱点估计及同向三片约化来自与工具侧的交叉复核。

## 读数范围

对固定 \(w=3,h=2\) 或任意不退化物理 \(h\)，原族若有 \(J_R(2b)\) 的正指数上端，就可由 (5)–(7) 读取同一指数。更早的 (19) 也给该方向。新用途是可以直接上控 **(2) 在公共两起点分布下的平均差异**，不必上控三圆压力。反向把 (7) 写成 \(J_R\) 的上端一般不成立。令 \(h\downarrow0\) 而 \(w\) 保持正，交换布局相同，\(J_R(R-2w)\) 仍可严格为正。用严格正两态半群在越来越细的格上即可复核。
