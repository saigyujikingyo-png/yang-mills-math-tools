# 长弧中点和一份反号高斯变量

本页给出两片的一个加强版**充分判据**。额外条件只看筛选后长弧的对数核，
可以容许一部分负谱及较小的非分离误差。
原两片的 Shannon 共同信息和总变差输入仍是 [TIPS](../physical-positive97/TIPS.md) 中的量。
未在 Wilson 上证明新增的符号或范数估计。

取 [WINDOW §1–3](../physical-thick97/WINDOW.md) 的上游输入、真实两带及读数
\(X,Y\in[-1,1]^M\)，\(M\asymp R^3\)。若有指定支撑相在 \((0,g)\) 有谱，
\(Cg\le3/2\)，则有固定 \(h,p>0\)，\(\gamma<g,\ C\gamma<3/2\)，
\(b=C\log R+O(1)\)，使真律满足
\[
  E=\{X\cdot Y>z\},\quad z=M e^{-\gamma b}/4,\qquad
  \mathbb P(E)>p,\qquad
  \log E_{\mathbb P}e^{u\cdot X},\ \log E_{\mathbb P}e^{u\cdot Y}
                      \le 2\|u\|^2.                               \tag{M1}
\]
以下只处理充分大的盒，\(h\le b,\ 8b<R\)。两栏暂记为 \(A=X_0,B=X_b\)
两张完整原片，勿与上式的向量混用。候选 \(Q^0(J,A,B)\) 满足
\[
 {\rm TV}(Q^0_{AB},P_b)\le p/1000,\quad
 H=I_{Q^0}(J:A,B),\qquad d=I_{Q^0}(A:B\mid J).
\]
两量可假定有限。标签及片空间均取标准 Borel 空间。记
\[
 t=\log4+1000(H+d+1)/p,\qquad \tau=4t.
\]

## 1　只截长弧两端

令 \(U_s\) 为 [BRIDGE (1)](../physical-block97/BRIDGE.md) 的正核，
\(\operatorname{Tr}U_R=1,\ \|U_s\|\le1\)，片底测度为 \(\lambda\)，
\(\rho(x)=U_R(x,x),\ g_*(x)=\sqrt{\rho(x)}\)。
在密度比中记 \(T_s=\log(U_s/(g_*\otimes g_*))\)。
按 [TIPS (14)](../physical-positive97/TIPS.md) 和
[BRIDGE (2)](../physical-block97/BRIDGE.md)，
\[
 \Pr(D_b>t)\le4p/1000,\qquad
 \Pr(T_b>2t)\le4p/1000+e^{-t},\qquad D_b=T_b+T_{R-b}.              \tag{M2}
\]
采用软截断
\[
 D(x,y)=\frac{U_b(x,y)}{1+\exp(T_b(x,y)-\tau)},\qquad
 k(x,y)=(D\,U_{R-3b}\,D^\top)(x,y).                              \tag{M3}
\]
在长补弧的两端各往内走 \(b\)，分别在 \((X_0,X_{-b})\)
和 \((X_b,X_{2b})\) 上按 \(D/U_b\) 用独立私有种子接受，合取为 \(F\)。
每边删去的质量至多 \(4p/1000+e^{-t}+e^{-2t}\)，由 (M2)。
如此所余两端密度为 \(U_b(A,B) k(A,B)\)。短弧上的 \(U_b(A,B)\) 完全没动。
软截断确保固定原格上 \(k\) 光滑且逐点严格正。光滑性只在需要固定盒核分解时使用。

设
\[
 h_k(x,y)=\log\frac{\sqrt{k(x,x)k(y,y)}}{k(x,y)}\ge0 .
\]
有下面与 (M2) 不同的**对角**估计
\[
      k(x,x)\le e^{2\tau b/(R-2b)}\rho(x).                         \tag{M4}
\]
证明令 \(a_x(s)=(D U_s D^\top)(x,x)\)，它是正谱幂的非负加权和，故对数凸。
可按 \(U_0=I\) 加入零端点，零本征空间只可能把零时刻上端增大。
由 \(D\le e^\tau g_*\otimes g_*\) 得 \(a_x(0)\le e^{2\tau}\rho(x)\)，
由 \(D\le U_b\) 与真实格步核非负得 \(a_x(R-2b)\le\rho(x)\)。
在 \(R-3b\) 插值即得。
另一方面
\[
 E_{\mathbb P}\!\left[1_F\,\frac{g_*(A)g_*(B)}{k(A,B)}\right]
       =\langle g_*, U_b g_*\rangle\le1 .
\]
所以在 \(F\) 上再去掉真质量至多 \(e^{-t_*}\) 的一份，可得
\[
                   h_k(A,B)\le 2\tau b/(R-2b)+t_*,
                      \qquad t_*=\log(1000/p).                    \tag{M5}
\]
这一步给的是对数距离的真概率上端。它还没有给对数核的符号。

## 2　新增条件及结论

先给容易核查的一种条件。设有有限维实向量值函数 \(f,q\) 和 \(u\ge0\) 使
\[
 \left| \tfrac12\|f(x)-f(y)\|^2-\tfrac12\|q(x)-q(y)\|^2-h_k(x,y)
   \right|\le u,\qquad
                    \int\|q(x)\|^2\,d\rho(x)\le L .               \tag{M6}
\]
函数可逐盒逐格改变。要求 (M6) 的第一式在所用的全部片对上成立，至少要覆盖
\(Q_J^0 Q^0_{A|J} Q^0_{B|J}\) 几乎处处。
则有
\[
 \boxed{\qquad z\le C_p\bigl(H+d+L+1+\sqrt{M(d+u+1)}\bigr).
                  \qquad}                                        \tag{M7}
\]
若 \(H+L\le R^{\alpha+o(1)},\ d+u\le R^{\delta+o(1)}\)，
\(0\le\alpha,\delta<3\)，两片误差趋零，同一提取上有
\[
        \boxed{\quad \Delta_\xi\ge C^{-1}
                       \min\{3-\alpha,(3-\delta)/2\}.\quad}        \tag{M8}
\]
取反证时先固定相及比右端低且仍有谱的开窗，常数 \(p\) 在此时才确定。
由于核 (M3) 用到了 \(p\)，应用 (M8) 时须对任意小的固定 \(p>0\)
在相应的同一提取上能支付 (M6) 费用。另一读法是将 \(1000/p\)
换成趋无穷的次幂小因子，保住每一个固定见证的误差余量。
此读法中 (M7) 右侧的 \(H+d+1\) 要相应乘上该因子。
两版都只需任意大盒、每盒任意深的指定细化可实现，常数可依赖见证。

例如若 \(\log k\) 条件正定，即对和为零的实系数总有
\(\sum c_i c_j\log k(x_i,x_j)\ge0\)，可取 \(L=0\) 和任意 \(u>0\)。
事实上以固定点 \(o\) 作双端去常量后得到正半定核，取其 Gram 向量 \(f\)，
则 \(h_k(x,y)=\|f(x)-f(y)\|^2/2\)。连续性、紧性给有限网，
再投影到网点向量的有限维张成内即可一致逼近。
更一般地，可将以 \(\rho\) 双端去均值的 \(\log k\) 的**负谱迹范数**
用作 \(L\)，只收负部。固定原格的光滑紧群核有绝对可和的分离展开，
例如用坐标图和光滑截断后逐端取傅里叶系数。
为了具体说明为何可用这份负谱迹，令 \(K\) 为去均值的积分算子。
片空间是紧李群的有限直积，底密度光滑严格正。对任意整数 \(m\)，
\(K\) 连续映到 \(H^m\)。非零本征对 \((\lambda_j,\phi_j)\) 按模递减，
插值与 Sobolev 嵌入给
\(\|\phi_j\|_\infty\le C_m|\lambda_j|^{-s/m}\)（固定 \(s>\dim/2,\ m>s\)）。
用傅里叶截断近似核的算子范数，得到 \(|\lambda_j|\le C_N j^{-N}\)
对任意 \(N\) 成立，常数仅在该格有限。取 \(m>2s\)，谱级数绝对一致收敛。
正负部分分别取 \(\sqrt{|\lambda_j|}\phi_j\) 为坐标，截到 (M6) 精度。
去均值前后的单端项被距离差消去。没有主张固定格的光滑常数能跨盒使用。

## 3　中点标签的共享费用

在 \(X_{-b}\) 和 \(X_{2b}\) 之间尚有长 \(R-3b\) 的弧。
在其中间取一张真片 \(S\)，两侧距离 \(s,s'\) 尽量相等，均大于 \(b\)。
记 \(\mathcal A,\mathcal B\) 为长度 \(b\) 的两条外带，包含接受种子。
给 \(A,B,F\) 后 \(S\) 的真条件密度为
\[
        \frac{(D U_s)(A,S)(D U_{s'})(B,S)}{k(A,B)} .               \tag{M9}
\]
给这三张片并保留 \(F\) 后，左右外带按各自端点独立，左边只用 \(A,S\)，
右边只用 \(B,S\)。这是原桥分解在两侧分别按接受条件归一。

\(S\) 与两条外带的费用也可由 (M2) 控制，不能仅算它与 \(A,B\) 的费用。
在未筛选的真律下，记 \(A'=X_{-b}, B'=X_{2b}\)，则
\[
 L_S=\log\frac{d\mathbb P(S\mid\mathcal A,\mathcal B)}{d\rho(S)}
        =T_s(A',S)+T_{s'}(B',S)-T_{R-3b}(A',B').
\]
对任意 \(b<v<R\)，[BRIDGE (3)](../physical-block97/BRIDGE.md)
用 \(t=b,\ h=v-b\)，给
\(T_v(X_0,X_v)=T_b(X_0,X_b)-T_{R-v+b}(X_b,X_v)-L(b,v-b)\)。
后两项取负号后的指数期望各至多一，结合 (M2) 得
\(\Pr(T_v>4t)\le4p/1000+3e^{-t}\)。
由 (2) 最后一个负号项的指数期望也至多一。
故删去真质量至多 \(8p/1000+7e^{-t}\)，有 \(L_S\le9t\)。

取 \(G\) 为 (M1) 的 \(E\)、\(F\)、(M5)、\(L_S\le9t\) 以及
\(dP_b\le2dQ^0_{AB}\) 的交。最后一项删去至多 \(2p/1000\)。
由并集界 \(\eta=\mathbb P(G)\ge p/2\)。
在真实 \(\mathbb P(\cdot|G)\) 后按 \(Q^0(J\mid A,B)\) 补标签，记新律为 \(Q\)。
于是
\[
 \begin{split}
   Q_{JAB}&\le(2/\eta)Q^0,\qquad Q_{XY}\le\mathbb P_{XY}/\eta ,\\
   I_Q(J:\mathcal A,\mathcal B)&\le(2/\eta)(H+1/e),\\
   I_Q(S:\mathcal A,\mathcal B\mid J)&\le 9t+\log(1/\eta).
 \end{split}                                                       \tag{M10}
\]
第二行用 \(Q_J^0\) 作候选边缘，对后验对数比取正部。
末行先用 \(S-(\mathcal A,\mathcal B)-J\)，
再用 \({\rm KL}(Q_{S,\mathcal A,\mathcal B}\Vert
 \rho\otimes\mathbb P_{\mathcal A,\mathcal B})\) 作上界。
限制真事件只多 \(\log(1/\eta)\)。这些估计不要求 \(J\) 离散。

## 4　高斯符号与剩余相关

补一份独立标准高斯噪声，发出
\[
       Z=N+m(A,B),\qquad m(A,B)=(f(A)-f(B),\,q(A)+q(B)).
\]
由 (M5)–(M6)
\[
 \tfrac12\|m(A,B)\|^2
    = h_k(A,B)+\|q(A)\|^2+\|q(B)\|^2+\varepsilon(A,B),
                           \qquad |\varepsilon|\le u .
\]
故用标准高斯作候选边缘，(M10) 及原律支配给
\[
  I_Q(Z:\mathcal A,\mathcal B\mid J,S)
     \le 2\tau b/(R-2b)+t_*+2L/\eta+u.                             \tag{M11}
\]
此处的高斯符号与[正号生成](../physical-source97/FLOOR.md)相反，
因为本页抵消 (M9) 的分母。大正谱只通过 (M5) 收费。

先以 \(Q^0_J Q^0_{A|J} Q^0_{B|J}\) 画两端，再按 (M9) 和相应的
\(F\) 后两条桥作扩展，最后按相同的 \(Z\) 核加高斯。所得概率记为 \(W\)。
在 \(Q\) 的支撑上 \(k(A,B)\le U_{R-b}(A,B)\)，所以相对 \(W\) 的散度满足
\[
 {\rm KL}(Q\Vert W)\le \log(2/\eta)+(2/\eta)(d+1/e).               \tag{M12}
\]
具体地，对相同的 \(Q^0_{JAB}\) 比较时，条件于两端，
真律限制到 \(F\) 的次概率密度正是 (M9) 的扩展核乘 \(k/U_{R-b}\le1\)。
再换成给 \(J\) 后的两边缘乘积，按 (M10) 第一式控制对数比正部。
这一步没有对 \(Q^0_{AB}\) 之后的整条桥使用总变差。

把 \(W\) 乘 \(e^\varepsilon\) 再归一为 \(\widetilde W\)。
给 \(J,S,Z\) 后，\(\widetilde W\) 的两条外带精确独立。
因为相对标准高斯的密度是 \(\exp(Z\cdot m-\|m\|^2/2)\)，
\(Z\cdot m\) 对两端可加，而
\[
             e^{-h_k(A,B)}/k(A,B)=1/\sqrt{k(A,A)k(B,B)} .
\]
其余每项均为单端因子。于是
\[
 I_Q(X:Y\mid J,S,Z)
  \le{\rm KL}(Q\Vert\widetilde W)
  \le \log(2/\eta)+(2/\eta)(d+1/e)+2u .                             \tag{M13}
\]
这里按真事件删去样本后通常并无条件独立性，独立只用于参考律。

将 (M10)–(M13) 放入 [REFINE (5)](../physical-positive97/REFINE.md)，
取 \(\lambda=2\)。若 \(u\le M\)，(M11) 的 \(u\) 被 \(\sqrt{Mu}\) 吸收，
若 \(u>M\) 则 (M7) 已显然。得到 (M7)，并按 (M1) 的严格指数余量得 (M8)。

## 5　适应给定的近似分量

还可把 \(m\) 换成 \(m_j(A,B)=u_j(A)+v_j(B)\)。
设对可测单边函数有
\[
 \tfrac12\|m_j(A,B)\|^2=h_k(A,B)+a_j(A)+b_j(B)+e_j(A,B).
\]
只要在 \(Q\) 下 \(E\|m_J\|^2/2\le L'\)，且
\(\log E_W e^{e_J}-E_Q e_J\le u'\)，上面的证明逐字给出
\(z\le C_p[H+d+L'+1+\sqrt{M(d+u'_++1)}]\)。
若不想使用事后事件，可在 \(Q^0\) 下控均方，再用 (M10)。
误差则在乘积参考下控 \(\log E_W e^{e_J}\)，在 \(Q^0\) 下控 \(E(e_J)_-\)。
特别可取 \(m=0\) 考查单端函数拟合后剩下的长弧**乘法**误差。
通过此步的费用按条件分量计算，允许与全局负谱迹不同。
