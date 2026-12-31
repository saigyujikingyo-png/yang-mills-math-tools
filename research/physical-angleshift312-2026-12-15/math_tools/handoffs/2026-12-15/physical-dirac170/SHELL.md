# 宏观过渡时先扣掉总作用量

2026-12-17。DK15–27。用 [DK1–14](DUAL.md) 的有限格记号、[共同输入](../physical-stride168/INPUT.md) 及 [EX96、97](../physical-press169/TRIPLE.md) 的普通 S1 无界子列。这里 \(Y=\beta S/\sqrt V\) 是**单份**总作用量的位置，\(P_Y\) 是以它为条件的投影，\(P_\angle={\bf1}_{\{0\}}(A_\angle)\ge P_Y\)。真正的双份总能量及它的全部固定方向仍由 DK2 自动扣掉。

## 1　同一格上的过渡时间

令 \(h=e_A,\ \bar h=\Pi_{\mathscr G} h\) 为全格平移及点规平均，\(p(m)=\langle h,(1-e^{-mH_0})h\rangle\)，
\(m_A=\min\{m\in\mathbb N_{\ge1}:p(m)\ge1/4\}\)。这里 \(m\) 是辅助扩散的原时长，在 EX97 中应代 \(T=m/Z_*,\ Z_*=XL^2\)。由 [ST1](../physical-stride168/WINDOW.md)、[FO1](../physical-fisher159/README.md) 及下述有限格上端，
\[
 \|h-\bar h\|^2+p(1)\le C/X,\qquad
 \boxed{\quad cXL^2\log X\le m_A\le e^{C\beta L^3}=e^{o(V)} .\quad}
 \tag{DK15}
\]
下端把 \(m=cZ_*\log X\) 代入 EX97，取小固定 \(c\) 后用单调性。仅 [EX116](../physical-press169/FOUR.md) 中保留的好号也够，坏号总质量为 \(O(X^{-3/10})\)。这些输入没有给 \(m_A=O(V)\)。

上端从两份独立原场 \(U,V'\) 的单份方差出发。按格点字典序，在每点按固定次序把四根正边从 \(U\) 依次换成 \(V'\) 的值。每个确定切口的当前场 \(Z\) 与互补场 \(Z'\) 保持积 Haar，只有跨切口的面改变两份总价。跨面数至多 \(C L^3\)，因为各坐标线上字典前缀是初段，每个方向至多两次跨越，当前点至多另付固定张面。因此当前双场密度至多是 \(\rho\otimes\rho\) 的 \(e^{C\beta L^3}\) 倍。换一根时 \(Z'\) 的该根在独立参考律下为 Haar，后者至多是给 \(Z\) 其余边后真条件律的 \(e^{12\beta}\) 倍。取望远镜及 Cauchy 得
\[
 \operatorname{Var}_\rho f
   \le C V e^{C\beta L^3}\sum_e\|(I-P_e)f\|^2
   \le C\beta V e^{C\beta L^3}\langle f,H_0 f\rangle ,
\]
末步为 [OD51](../physical-order166/README.md)。原律点规对称保证上述单根 Haar。此处的双场路径只证单份粗上端，不作为 \(T\) 允许的更新。因 \(1-\sum p_j^2=1-O(1/X)\)，上端成立。原限序的 \(\beta=O(\log L)\) 即给最后等号。

## 2　总作用量的最小二乘扣除

取
\[
 R_m=\frac{mH_0}{1+mH_0},\quad
 d_m=\inf_b\langle h-b(Y),R_m(h-b(Y))\rangle,\qquad
 Q=\inf_b\langle\bar h-b(Y),R_m(\bar h-b(Y))\rangle .
 \tag{DK16}
\]
这里 \(b\) 可取任意有限列的平方可积函数。两式的最优 \(b\) 相同，模常数唯一，在固定格上存在，因为 \(R_m\) 在去常数空间有正下端，且 \(Y\) 对称不变。于是 \(0\le d_m-Q=\langle h-\bar h,R_m(h-\bar h)\rangle\le C/X\)。记 \(r=\bar h-b(Y)\)，
\[
 W^0=\sqrt m\,D(I+mH_0)^{-1}r,\qquad W=e^{-H_1}W^0 .
\]
最优条件及谱恒等式为
\[
 \begin{split}
 &P_Y R_m r=0,\qquad
 \sqrt m\,\delta W^0=R_m r,\qquad
 \sqrt m\,\langle h,\delta W^0\rangle=Q,\\
 &\|W^0\|^2+m\|\delta W^0\|^2=Q,\qquad
 \mathfrak h(W^0)=\|\delta W^0\|^2,\qquad
 \boxed{\,P_Y a_x(W^0)=0\quad\text{每个 }x.\,}
 \end{split}\tag{DK17}
\]
末式用平移平均和总作用量分部。对任意光滑实 \(\phi\)，
\[
 \left\langle\phi'(Y),V^{-1/2}\sum_x a_x(W^0)\right\rangle
             =\langle\phi(Y),\delta W^0\rangle=0 .
\]
有限格 \(Y\) 的范围紧，每个多项式都是一阶原函数的导数，遂得总和的条件均值为零。各点给 \(Y\) 后相同，故逐点为零。这里没从 \(\delta W^0\) 的无条件均值为零推出结论。

由 [OD7–9](../physical-order166/README.md)、[WF4–5](../physical-forms162/README.md) 给出
\[
 \begin{split}
 m\|\delta W\|^2+N_d(W)&\le C_d Q,\qquad
 N_1(W-W^0)\le C Q/m,\\
 \|P_Y a^\circ(W)\|^2&\le C Q/m,\qquad
 \sqrt m\,\langle h,\delta W\rangle\ge Q-\sqrt{p(1) Q}.
 \end{split}\tag{DK18}
\]
确实 \(1-e^{-x}\le \min(x,1)\)，\(H_1\) 谱控制 \(W-W^0\) 的零阶和型能，势 Hessian 算子范数至多二十四，故也控制一级导数。逐根力乘子用 SH12，再用 DK17。末项将一单位热流传到 \(h\)，\(\|(I-e^{-H_0})h\|^2\le p(1)\)。不要求最优 \(b\) 有格间统一的二范或上确界。

## 3　固定空间全部去掉后的判据

用 DK7 的 \(d_x\) 及 DK3、14。置
\[
 q=(I-P_\angle)a^\circ(W)
   \quad\text{或}\quad
 q=(I-P_\angle)t^\circ(W),\qquad
 {\cal F}_m(q)={\cal B}_m(q)\quad\text{或}\quad{\cal L}_m(q).
\]
仍是同一份原场的测量，每个运算保留所有列。对整数 \(m\ge1\) 有
\[
 \boxed{\displaystyle
  1-\Gamma_m\ \ge\
   \frac{c\, [Q-C\sqrt{p(1)Q}-C\sqrt{mVQ}\,e^{-cV}]_+^2}
                        {Q+{\cal F}_m(q)} .}
 \tag{DK19}
\]
分母为零取零。由 DK15，\(m=m_A\) 或固定倍 \(m_A\) 时，指数余项消失。这里 \(P_\angle\) 是单份原角向算子的**精确固定投影**，包括罕见壳上的其余方向。

**证明。** 在 DK2 取极小点 \(w=(I+mG)^{-1}Jh\)。因 \(-G\) 是有限根速率的条件重抽生成元，指数时间平均为 Markov 收缩，故 \(\|w\|_\infty\le2\)（逐场列的欧氏范数）。用 DK12 的逐点中心化 \(c_x\)，每项 \(\|c_x\|_\infty\le C\)。由 [SC3、19](../physical-scales159/README.md) 的高概率连通，任意有界有限列 \(v\) 有
\[
       \|(P_\angle-P_Y)v\|\le C e^{-cV}\|v\|_\infty .
 \tag{DK20}
\]
SC3 的好集与列无关，\(P_\angle v\) 为 Markov 迭代的强极限，在好集上等于 \(Y\) 的函数并保列范数上端。给好集作条件平均，空纤维取零即证。此处 \(L\ge C\beta\) 沿原限序成立。

在 DK11 的余项 \({\cal R}(a^\circ(W))\) 与 \(w\) 的配对中，将 \(P_\angle\) 部分分成两份。\(P_Y a^\circ(W)\) 由 DK18 和 \(\|c\|\le C\|w-Jh\|\) 支付，另一份把 \(P_\angle-P_Y\) 移到 \(c\)，由 DK20 至多 \(C\sqrt{VQ}e^{-cV}\)。交换项同样。余下的 \(q\) 用 DK13 或 DK14。若采用对角迹，则差为 \((I-P_\angle)b_{\rm div}\)，其中 \(b_{\rm div}=a-t\)。由 DK13 后的估计及 \(P_\angle\) 与格 Laplace 对易，该差的费用至多 \(C Q\)。合并 DK18、DK2 即得 DK19。若只保留 \(I-P_Y\)，同样结论**无需**指数余项，且无需 \(L\ge C\beta\)。

**另一个直接可测的零动量公式。** 若沿用 SH37 的试量，仅将 \(h\) 平移平均，暂不扣 \(b\)，令 \(p_Y\) 为 \(Y\) 的密度，
\(g(y)=E[\delta W\mid Y=y]\)，\(B(y)=E[\widehat a(0)\mid Y=y]\)。则
\[
 p_Y(y)B(y)=-\int_{-\infty}^y p_Y(s)g(s)\,ds,\qquad
 {\cal L}_m(P_Y a^\circ)=m\|B-E B\|^2 .
 \tag{DK21}
\]
分部证第一式的分布导数，紧支撑定积分常数。第二式由平移不变。若 \(Y\) 本身有一致的一维 Poincaré 常数，则 \(\|B\|\le C\|g\|\)，以任意原函数和导数配对即可。DK19 不用这条额外假设。

## 4　为什么扣完总作用量仍能留下宏观信号

以下只用 \(p(m)\ge1/4\) 和同一真号，\(m\) 无上限。由 [AG24 及其后的指数倾斜](../physical-angle160/README.md) 可得对任何 \(k\) 个区间之并 \(I\)，总长 \(B\)，任意 \(1\le D\le c_0\sqrt V\)，
\[
 \boxed{\displaystyle
 \frac{p(m)}{2}\le C\left[
   \frac{k+B/D}{X}+\Pr(Y\notin I)+D^{-2}+
          \frac{e^{C D^2}}{D}d_m+e^{-c\beta V}\right].}
 \tag{DK22}
\]
重点是 \(d_m\) 量度**首末差的可预测性**。允许 \(h-b(Y)\) 有很大的静态方差，只要求其在这只辅助钟上的损失小。AG25 本身处理静态解码，以下给出所需变化。

**条件波动。** 留下 [SC20](../physical-scales159/README.md) 的同一批零色边，去掉 \(h\) 所读的边，给定其余场 \(W'\)。\(h\) 在 \(W'\) 中可读。给外部后这些边独立。对任意 \(f\)，这批边整组重抽的亏损至多一次完整扫描的损失乘二，理由是先施整组投影之后的范数只能下降。再用 OD52 及 \(m\ge1\) 得
\[
 E\operatorname{Var}(b(Y)\mid W')
  = E\operatorname{Var}(h-b(Y)\mid W')\le C d_m .
 \tag{DK23}
\]
去掉概率 \(e^{-c\beta V}\) 的坏 \(W'\)，给定 \(W'\) 后 \(Y\) 的方差至多常数，密度在 \(m_{W'}=E[Y\mid W']\) 左右距离 \(D\) 内至少 \(c e^{-C D^2}\)。这正是 AG24 后的结论。它只需 \(V/3\) 根六钉长度至少四，给每根缩放轴向坐标的 \([1,2]\) 均匀分量，先在条件律作指数倾斜再用中心密度下端。

**把整列 \(b\) 压到低维。** 把 \(I\) 的每段向两侧各扩 \(D\)，分成长度至多 \(D\) 的小段，并给每段取中心 \(z_j\)。共有至多 \(C(k+B/D)\) 段。令 \(U\) 为下列确定向量的张成空间
\[
       B_j=D^{-1}\int_{z_j-D/2}^{z_j+D/2} b(s)\,ds .
\]
只需保留有好外部均值 \(m_{W'}\) 落入的段，空段删掉。严格地可删掉好外部概率为零的段。正概率的段上条件密度下端使该积分有定义。若 \(m_{W'}\) 在某段，其对应的积分区间全在半径 \(D\) 内。于是正交投影 \(\Pi\) 到 \(U^\perp\) 满足
\[
 E[|\Pi b(Y)|^2\mid W']
     \le C(1+e^{CD^2}/D)\operatorname{Var}(b(Y)\mid W').
 \tag{DK24}
\]
这是把条件均值与该 \(B_j\) 作 Jensen。上述好外部缺失概率至多 \(\Pr(Y\notin I)+C/D^2+e^{-c\beta V}\)，由条件方差上端得到。无需在余下外部控制 \(b\) 的大小。

\(R_m\) 是以均值 \(m\) 的指数时长观察单份扩散的首末差二次型。两端外部都好且均值都在扩段内时，把 \(\Delta\Pi h\) 拆为 \(\Delta\Pi(h-b)+\Delta\Pi b\)，后者按 DK23–24 对两个边缘收。其余事件用 \(|\Delta\Pi h|^2\le4\)。被删方向对整表损失至多
\(\|(1-\Pi)h\|^2\le(\max p_j)\dim U\le C(k+B/D)/X\)。
最后用 \(R_m\ge(1-e^{-mH_0})/2\)，得到 DK22。整个论证不把两端说成条件独立样本。

取 \(I\) 为以 \(EY\) 为心长度 \(\epsilon D X\) 的区间，\(\epsilon\) 足够小。在 \(d_m\) 足够小时取 \(D^2=\min(c_0^2 V,c_1\log(c_2/d_m))\)，\(c_1\) 足够小，使含 \(d_m\) 的项、\(D^{-2}\) 项均小。用 Chebyshev 得
\[
 \boxed{\displaystyle
 \frac{\beta^2\operatorname{Var}_\rho S}{V}
       \ge cX^2\min\{V,[\log(c_2/d_m)]_+\}.}
 \tag{DK25}
\]
因此若比热沿所选子列至多任意固定倍 \(X^2\)，则 \(p(m)\ge1/4\) 时 \(Q\) 有正下端。甚至只需存在总长 \(O(X)\)、段数 \(o(X)\) 的区间并，漏掉的概率小于一个足够小的固定常数。先取固定大 \(D\) 再取原限序即可。没有给原比热加上端。

## 5　还剩多少实际检验

令 \(m=m_A\)。若 \(Q\) 有正下端而 \(1-\Gamma_m\to0\)，则 DK19 强迫对每个固定 \(0<\epsilon<1\) 同时有
\[
 \boxed{\displaystyle
 \sum_{\omega_k\le\epsilon}
 \left\langle\widehat q(k),
    \frac{{\bf1}_{(0,\epsilon]}(A_\angle)}
         {A_\angle+\omega_k+m^{-1}}\widehat q(k)\right\rangle
       \longrightarrow\infty .}
 \tag{DK26}
\]
这里 \(q\) 可分别取 DK19 的原力和同边迹版本。DK18 给 \(\|q\|^2\le C Q\)，交集外至多 \(C Q/\epsilon\)。所以连零动量也只剩**非固定的慢角向分量**。更强地，DK14 的带负交叉项时间积分也须发散。若该积分有界，就有正比例末端换序扣除后的真号对损失。若积分有界且 \(1-\Gamma_m\to0\)，则 \(Q\to0\)，由 DK16、25 得比热除以 \(X^2\) 发散。以上均为同一格上的单份判据，不需要附加副本。

还可直接定位受影响的标签。若 \(Q\ge q_*>0,\ 1-\Gamma_m\to0\)，由 DK2 及 \(G\ge A_\angle\otimes I+I\otimes A_\angle\)，
\[
 \langle h,m A_\angle(1+m A_\angle)^{-1} h\rangle=o(1),\qquad
 \|(1-P_\angle)h\|^2\ge q_*-o(1).
 \tag{DK27}
\]
第二项用 \(d_m\le\|(1-P_Y)h\|^2\) 及 DK20。因此存在 \(\eta\downarrow0\)，原号在 \(0<A_\angle\le\eta/m\) 的总平方投影至少 \(q_*-o(1)\)。将各列按 \(p_j^{-1/2}\) 归一后由正压缩的迹，至少 \(cX\) 维共同原系数有固定正下端的投影平方。这个结论和 DK26 用的是同一只单份角向钟，前者查标签，后者查对角迹。未证明 DK26 的反向上端，未从 \(m_A\) 处的正损失推出在 \(o(XL^2\log X)\) 处的正损失。后者会直接冲突于 EX97 与 SH4。
