# 从两张真片到两条外带，只需信息密度的分位数

这里是有限正核的不等式。先把时间步长作为单位，所有时长取格点。可把尺度同时换成物理单位。给定整张内片后，各条相邻开弧按真实桥条件独立。底测度取片空间的同一测度，记实对称的时间核为 \(U_t\)，按整圆令
\[
     U_s U_t=U_{s+t},\qquad \operatorname{Tr}U_R=1,\qquad
     \|U_t\|_{\rm op}\le1 .
\]
乘法为积分核合成。真实正格步逐点严格正。允许规范投影留下零本征值。这里不需要非格点的逐点正性。令 \(X_t\) 表示真圆的完整原片，\(\rho(x)=U_R(x,x),\ g_*=\sqrt\rho\)，并记
\[
 T_s(x,y)=\log\frac{U_s(x,y)}{g_*(x)g_*(y)},\quad
 P_s(dx\,dy)=U_s(x,y)U_{R-s}(x,y)\,dx\,dy,\quad
 D_s=\log\frac{dP_s}{d(\rho\otimes\rho)}=T_s+T_{R-s}.                 \tag{1}
\]
所有概率和分位数都取真实同圆律。与[第 95 轮双臂 (46)](../physical-order95/TWOARMS.md) 一样，
\[
  E_{P_s} e^{-T_s}=\langle g_*,U_{R-s}g_*\rangle\le1,\quad
  E_{P_s}e^{T_s-D_s}\le1 .                                          \tag{2}
\]

## 1　逐段望远镜

固定正格长 \(h,b\)，对任意 \(b\le t<R-h\)，令
\[
 \begin{split}
 L(t,h)&=T_t(X_0,X_t)-T_{t+h}(X_0,X_{t+h})
                                 -T_{R-h}(X_t,X_{t+h})\\
 &=\log\frac{P(X_t\mid X_0,X_{t+h})}{P(X_t\mid X_{t+h})}.
 \end{split}                                                       \tag{3}
\]
式中条件密度对实际样本取值，末式直接用
\(U_t(x,y)U_h(y,z)/U_{t+h}(x,z)\) 除以 \(U_h(y,z)U_{R-h}(y,z)/\rho(z)\)。
故 \(Ee^{-L(t,h)}=1\)。取所有 \(s_i=t-(k-i)h\)，
\(k=1+\lfloor(t-b)/h\rfloor,\ 1\le i\le k\)。若 \(s_1>b\) 再在最前面放一小段
\[
 L_{\rm pre}=L(b,s_1-b).
\]
若 \(s_1=b\) 略去该段。共 \(n=k\) 或 \(k+1\) 段，以下求和把可能的前段算在内。每段起点记为 \(s\)，长度记为 \(h_s\)。在同一条真路径上逐项消去给
\[
 \sum_s L(s,h_s)= T_b(X_0,X_b)-T_{t+h}(X_0,X_{t+h})
                       -\sum_s T_{R-h_s}(X_s,X_{s+h_s}).            \tag{4}
\]
特别有某个非负随机变量 \(V\) 使
\[
               \sum_s L(s,h_s)_+\le (D_b)_+ +V,\qquad EV\le2+2n .  \tag{5}
\]
取 \(V\) 为 \((T_b-D_b)_+\)、\((-T_{t+h})_+\) 及各段
\((-T_{R-h_s})_+,(-L(s,h_s))_+\) 的和。每项期望至多一，来自 (2)–(3)。
真尾 \(D_b\) 的均值不进入此式。

## 2　从末段向前拉一整排尾概率

将 (3) 的三个点平移反射，得到同分布的
\[
 \widehat L_t=\log\frac{P(X_0\mid X_{-h},X_t)}
                         {P(X_0\mid X_{-h})}.
\]
对 \(0<s\le t<R-h\)，给定 \(X_{-h}\) 后是开桥，故 \(X_0,X_s,X_t\) 成 Markov 链。条件于 \(X_{-h},X_s,X_t\) 后，\(X_0\) 的条件密度只需 \(X_{-h},X_s\)。积分 \(X_0\) 即得
\(E e^{\widehat L_t-\widehat L_s}=1\)。
若核仅非负，存在共同支撑的问题，等号可相应放成上界一。这里直接用严格正。
所以任意 \(u>0\) 都有
\[
    P\{L(s,h)>u\}\ \ge\ P\{L(t,h)>2u\}-e^{-u}.                     \tag{6}
\]
耦合只为证单项尾概率。求和时始终回到 (4)，未把两种耦合当成同一条路径。

取 \(\tau\ge0\)，记 \(p=P\{D_b>\tau\}\)。在该事件上计数至多 \(k\)，其余用 (5) 除 \(u\)。结合 (6) 对等长的 \(k\) 段求和即得
\[
 \boxed{\quad
  P\{L(t,h)>2u\}\le p+e^{-u}+\frac{\tau+2+2n}{ku} .
 \quad}                                                             \tag{7}
\]
特别是 \(p\) 的系数恰为一。若某些短段是零余量，可用只包含正长段的原公式。

## 3　补弧两端的真实扩带

取 \(R>2b+2h\)。令 \(X=X_0,\ Y=X_b,\ L=X_{-h},\ W=X_{b+h}\)。
负带从 \(X\) 向负方向至 \(L\)，正带从 \(Y\) 向正方向至 \(W\)。两带含各自的内部路径。用 \(K_X,K_Y\) 分别表示单给 \(X\)、单给 \(Y\) 时本侧带的真条件分布。只在比较律中独立生长。由真实桥密度约去两带内部路径后，整表 \(\mathbb P\) 对 \(P_b K_X K_Y\) 的对数密度为
\[
 \begin{split}
 D_{\rm ext}
 &=\log\frac{\rho(X)\rho(Y)U_{R-b-2h}(W,L)}
                          {U_{R-b}(X,Y)U_{R-h}(L,X)U_{R-h}(Y,W)}\\
 &= \big[T_{R-b-2h}(W,L)-T_{R-b-h}(Y,L)-T_{R-h}(Y,W)\big]\\
 &\hspace{6mm}+\big[T_{R-b-h}(Y,L)-T_{R-b}(Y,X)-T_{R-h}(L,X)\big].  \tag{8}
 \end{split}
\]
第一项按从 \(L\) 逆时间走到 \(W\) 再至 \(Y\) 的次序读，第二项从 \(Y\) 正向走到 \(L\) 再至 \(X\)。两项分别与 \(L(R-b-2h,h)\)、\(L(R-b-h,h)\) 同分布。下文仍以 \(L\) 单独出现表示端片。取
\(k_*=1+\lfloor (R-2b-2h)/h\rfloor\)。则
\[
 \boxed{\quad
 \mathbb P\{D_{\rm ext}>4u\}
  \le 2p+2e^{-u}+\frac{2}{u}\left(\frac{\tau+4}{k_*}+2\right).
 \quad}                                                             \tag{9}
\]
本式只上控对数密度的概率尾。右端并未给出两条外带可以独立生长到总变差趋零。
在 \(h=R^{o(1)},\ b=O(\log R)\) 时，一次扩带只需
\(u=O_\delta(1+\tau h/R)\) 使最后两项之和不超过预定的 \(\delta>0\)。

## 4　用薄片正秩控制 (9)，保留乘积分量

给 \(P_b\) 的逼近 \(Q=\sum_{j=1}^r w_j Q_j^X\otimes Q_j^Y\)，总变差至多 \(\epsilon\)。
分量无需对称或有共同底密度。每一边把 \(Q\) 的边缘与真边缘取交，按该边缘上的 Radon–Nikodym 比分别稀释各分量，得到
\(Q'=\sum_j w_j A_j\otimes B_j\) 的次概率律。
\(A_j,B_j\) 各有质量至多一，\(Q'\) 的两边缘都受真边缘支配，而且
\(\int(dP_b-dQ')_+\le3\epsilon\)。各边单独稀释至多删 \(\epsilon\)。
对 \(E=\{D_b>\tau\}\)，固定任一支撑内的 \(y\) 后，其截面真边缘质量至多 \(e^{-\tau}\)。
在只稀释第一边的中间一步有 \(\sum_j w_j A_j\le\rho\)，故
\(w_j A_j\le\rho\)。于是
\[
 p\le3\epsilon+Q'(E)\le3\epsilon+r e^{-\tau}.                      \tag{10}
\]
最后一步用 \(B_j\) 的总质量至多一。

取 \(\mathbb Q=Q K_X K_Y\) 为正混合对照，给 \(j\) 后两带独立。
本侧还可各自加私有随机数。记 \(Z=dP_b/d(P_b+Q)\)，
\(B_0=\{Z>2/3\}\)，则 \(P_b(B_0)\le2\epsilon\)。
在 \(B_0^c\) 且 \(D_{\rm ext}\le4u\) 的整个支持上
\[
                     d\mathbb P\le 2e^{4u}d\mathbb Q .              \tag{11}
\]
于是若真带事件 \(E_0\) 有概率至少 \(a_0>0\)，先取 \(\epsilon\) 充分小，
\(\tau=\log r+\log(100/a_0)\)，再按 (9) 取 \(u\)，可使
\(G=E_0\cap B_0^c\cap\{D_{\rm ext}\le4u\}\) 有真概率至少 \(a_0/2\)。
例如可取 \(\epsilon\le a_0/100,\ u=(100/a_0)(1+(\tau+4)/k_*)\)。
置 \(H=\mathbb P(\cdot\mid G)\)，有
\[
        H\le(2/a_0)\mathbb P,\qquad
        D(H\Vert\mathbb Q)\le 4u+\log(4/a_0).                       \tag{12}
\]
此处 \(D\) 表示 KL 散度。相对真律是常数支配，相对正混合只需对数支配。
对正误差先固定 \(a_0\)，没有使用 \(a_0\to0\)。

若按 \(\mathbb Q\) 的后验给 \(H\) 加上 \(J\)，则同一 KL 仍成立，特别有
\(I_H(\text{左带}:\text{右带}\mid J)\le4u+\log(4/a_0)\)。
这是 (12) 对各个正规乘积分量分解相对熵的结果。
整个论证只用一只真圆。相对 [REPORT (10)](../physical-sheet96/REPORT.md)，没有为原长补弧使用真空 Doob 核，也没有对极小的真概率尾支付平均对数费用。
