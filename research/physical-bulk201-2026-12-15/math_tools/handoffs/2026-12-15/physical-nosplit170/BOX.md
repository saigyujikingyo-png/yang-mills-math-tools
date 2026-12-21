# 分票条件怎样传给真盒方差和熵

2026-12-17。本页取 [NS3–8](CAPACITY.md) 的 \(m=21,\ r=5\)，短源仍按原处读。另用同期的[逐面热桥 EZ2–5](../physical-einstein170/BRIDGE.md)。末节才用[固定宽度换形 EZ28–38](../physical-einstein170/BOX.md)。不调用这两份局部结果时，[NS8–19](CAPACITY.md) 及[两端判据](ENDPOINTS.md) 都不受影响。

## 1　同一表的费用

正边、原概率 \(\rho\)、\(\mathcal D=\beta^{-1/2}d\) 沿 [EZ1](../physical-einstein170/BRIDGE.md)。令 \(D_R(x)\) 收两端均在四维最大环距半径 \(R\) 以内的正边，\(P_D=E_\rho[\cdot\mid U_{D^c}],\ Q_D=1-P_D,\ d_D(g)=E_\rho[g\log(g/P_D g)]\)。下文
\(D\subseteq D_R(x),\ 1\le R\le L/16,\ y=R/L,\ \ell=\log X\)。

在原短源 \(t_h\pm a,\ a=\lfloor L/(10m)\rfloor\) 外，取
\[
 i_0=a+8,\qquad w=\max\{64^\nu:\nu\in\mathbb N,\ 64^\nu\le L/(4096m)\},
 \quad o_0=i_0+w+4.
\]
用半径 \(i_0\) 到 \(i_0+w\) 的分界，插入核用 \(t_h\pm o_0\) 的端片。用 [NS3](CAPACITY.md) 将 \(o\) 换为 \(o_0,\ s\) 换为 \(2o_0/L\)，记所得量为 \(\Delta_j\)，\(d_j\) 和 \(b_{hj}\) 均不变。记
\[
 \begin{aligned}
 \mathcal J&=\{j:\Delta_j\le X^{-1/2}\},\\
 A_j&=X\Pr(7\le S_j\le15)+\Delta_j^2,\qquad
 B_j'=X\Pr(4\le S_j\le17)+\Delta_j^2 .
 \end{aligned}                                                    \tag{NS61}
\]
这里 \(A_j\) 是标量费用，硬号仍记 \(I_j\)。由 NS4 和分票必有两带相异，
\[
 \sum_j\Delta_j\le C,\quad
 |\mathcal J^c|\le C\sqrt X,\qquad
 c X^{-2}\le\Delta_j^2\le A_j\le B_j'\le C\Delta_j
 \quad(j\in\mathcal J).
\]

有同一批光滑、点规和全平移不变的 \(0\le w_j\le1,\ j\in\mathcal J\)，其闭支撑两两不交。加上 \(w_0=1-\sum_{j\in\mathcal J}w_j\)，任意固定正次幂均光滑。取任意先固定整数 \(n\ge1\)，有
\[
 \boxed{\begin{aligned}
 &\rho\{w_j\ne I_j\}\le C\Delta_j/X,\qquad
    L^2\ell\|\mathcal D\sqrt{w_j}\|^2\le C A_j/X,\\
 &\|Q_D\sqrt{w_j}\|^2\le C A_j y^6/X,\\
 &d_D(w_j)\le C_n\,\frac{y^6}X
              \min\{A_j+B_j'y^n,\ (1+\ell)A_j\}.
 \end{aligned}}                                                   \tag{NS62}
\]
补号取 \(I_0=1-\sum_{\mathcal J} I_j\)，费用换为相应的和。给定任意固定 \(R_\circ\)，在末节的附加输入下，可在保持 NS62 的同时，对 \(1\le R\le R_\circ\) 加上
\[
      d_D(w_j)+\|Q_D\sqrt{w_j}\|^2
       \le C_{R_\circ}\,\frac{A_j}{X\ell}\,y^6 .                   \tag{NS63}
\]
只查 \(\Pr(\exists j:7\le S_j\le15)=O(X^{-3/2})\)，就有 \(\sum_{\mathcal J}A_j=O(X^{-1/2})\)，因每个场中至多三个号各得七票，且 \(\sum_{\mathcal J}\Delta_j^2\le C X^{-1/2}\)。故全部方差总和至多 \(C X^{-3/2}y^6\)，梯度平方总和至多 \(C X^{-3/2}/(L^2\ell)\)。熵的总和在全宽度可多付 \(1+\ell\)，若 \(4\) 至 \(17\) 票事件同样少则免付。窄盒另有 NS63。这些估计不改变硬号逼近误差 \(O(X^{-1})\)，也未把分票小量归入普通 S1。

## 2　共同分界与多数的导数

每段半径为 \(o_0\)。任意 \(D_R(x)\) 至多碰三段，因能碰到的中心所在时间弧长至多
\[
       2R+2o_0+O(1)
       \le (21/8+1/5+2/4096+o(1))\,L/21<3L/21-O(1).
\]
相邻中心间距至少 \(L/21-1\)。这论证还允许半径加任意预定常数。若 \(r\) 为二幂，\(1\le r\le w/4096\)，网盒 \(D_{2r}(z)\) 至多碰一段。每档各取极大 \(r\) 分离网。

对所有档上的任意概率权 \(\lambda\)，取 EZ4 的 \(u_{hj}^\lambda=K^\lambda(b_{hj})\)，容差 \(\eta=1/(8m)\)。这些量只读本段原边，振幅在 \(D_R(x)\) 至多 \(Cy\)。在同一平分界的 \(K_{*hj}\) 上，
\[
 |u_{hj}^\lambda-K_{*hj}|\le\eta,\qquad \sum_j K_{*hj}\le1 .
\]
后式用 EZ2 的 \(a(p)\le p\) 及同桥后验和为一。对只读其余各段的 \(0\le Y\le1\)，有
\[
 L^2\ell E Y|\mathcal D u_{hj}^\lambda|^2+
 L^2\sum_{r,z}\frac{\lambda_r}{r^2}E Y|Q_{D_{2r}(z)}u_{hj}^\lambda|^2
 \ \le\ C E Y b_{hj}.                                             \tag{NS64}
\]
只须对碰本段的网盒调用 EZ4，其余网盒左侧对应项为零。依赖 \(w/L\) 的常数在此取值范围内统一，因 \(w/L>1/(64\cdot4096m)\)。

记 \(e_h=|u_{hj}^\lambda-b_{hj}|\)，\(\partial_h\) 表本段两端完整片，\(\epsilon=X^{-1/16}\)。由 EZ5 和 [EZ18](../physical-einstein170/TABLE.md)，
\[
 E e_h^2\le C d_j/\epsilon,\qquad
 E[e_h^2\mid\partial_h]\le C E[b_{hj}\mid\partial_h].
\]
第二式用 \(e_h^2\le b_{hj}+u_{hj}^\lambda\)，再以 EZ5 将 \(u\) 放大到起伏、平分界两份真后验平均乘常数，两端都是各次分界外侧。按 [NS2](AUDIT.md)、[NS14](CAPACITY.md) 在五段插入这五个非负平方，有
\[
 X E\prod_{h\in T}e_h^2\le C(\Delta_j/\epsilon)^{5/2}
           \le C\Delta_j^2,\qquad |T|=5 .                         \tag{NS65}
\]
末步用 \(\Delta_j^{1/2}X^{5/32}\le X^{-3/32}\)。同一原号在各段复用，未要求原场的带间独立。

沿 NS15–16 取 \(f(b)={\bf1}_{|b|_1\ge11}\) 的多仿射延拓 \(F_j^\lambda=\widetilde f(u_{\cdot j}^\lambda)\)。用 \(Y_h=|\partial_{u_h}\widetilde f|^2\)，它只读其余段。若外面的虚拟字改动至多四位，只有外面原票在 \(6\) 至 \(14\) 时才会有恰十票。与本带报一同收，即 \(7\) 至 \(15\) 票。连同 NS65 有 \(X E Y_h b_{hj}\le C A_j\)。各段梯度在互不相交的边上。网盒碰一段时有精确式 \(Q_D F_j^\lambda=(\partial_{u_h}\widetilde f)Q_Du_{hj}^\lambda\)。故
\[
 L^2\ell\|\mathcal D F_j^\lambda\|^2+
 L^2\sum_{r,z}\frac{\lambda_r}{r^2}\|Q_{D_{2r}(z)}F_j^\lambda\|^2
          \le C A_j/X .                                          \tag{NS66}
\]

## 3　大盒的两种比较及去权

令 \(M_j={\bf1}_{S_j\ge11}\)。若原票至多六或至少十六，虚拟多数翻转至少要五个错误。按 NS65 求并再平方即有
\[
 E|F_j^\lambda-M_j|^2\le C A_j/X,\qquad
 E|F_j^\lambda-I_j|^2\le C\Delta_j/X .
\]
给盒外取两份条件独立原场。原票数相差至多三，若多数相异，至少一份原票在 \(7\) 至 \(15\) 之间。于是
\[
   \|Q_D M_j\|^2+\|Q_D F_j^\lambda\|^2\le C A_j/X.                \tag{NS67}
\]
另对固定原场 \(U\)，任改允许的一盒得 \(U'\)。若 \(S_j(U)\le3\) 或 \(\ge18\)，三段任改、其余至多错四处，仍有 \(3+3+4<11,\ 18-3-4\ge11\)。翻转必须有五个原已存在的虚拟误判，均来自未动段。因而同时对全部允许盒和改动，
\[
 \begin{aligned}
 |F_j^\lambda(U')-M_j(U)|&\le H_j^\lambda(U)
  :={\bf1}_{4\le S_j(U)\le17}+\sum_{|T|=5}\prod_{h\in T} e_h(U),\\
 E(H_j^\lambda)^2&\le C B_j'/X .
 \end{aligned}                                                    \tag{NS68}
\]
固定半径增量也允许。NS67 用真双根，NS68 用任意改动，这解释了两种票区间的差别。

每列按 [EZ22–23](../physical-einstein170/TABLE.md) 在档权单纯形上取有限子覆盖并分离，得到有限凸组合 \(F_j\)，NS66 中网盒项可换成各档费用的最大值。具体地，固定候选的费用向量与权配对连续，给二倍余量后得到开覆盖。若选出的有限个费用向量的凸包与各坐标都至多 \(2C A_j/X\) 的下正交域不交，用非负法向严格分离，归一后与该法向被某开集覆盖矛盾。对候选用相同凸组合，平方范数由凸性支付。梯度、误差和 NS67 不变，NS68 右侧取相同组合 \(H_j\)。振幅仍至多 \(Cy\)，因多仿射延拓对每一位均为 1-Lipschitz。

令 \(c_*=43/44\)。若两列在同场都满足 \(F_j\ge c_*\)，各自均有一个候选达到门槛。按虚拟票数的均值，两候选的 \(u\) 总和至少 \(22c_*=21+1/2\)，共同平分界则给 \(m(1+2\eta)=21+1/4\) 的上端。故取固定光滑台阶 \(\zeta\) 在 \(c_*\) 以下恒零、在 \((1+c_*)/2\) 以上恒一，\(T_j=\zeta(F_j)\) 满足 \(\sum_j T_j\le1\)。按 NS68，只要 \(H_j(U)<(1-c_*)/2\)，全部允许的 \(U'\) 上都有 \(T_j(U')=M_j(U)\)。对其余场用概率上端 \(C B_j'/X\)。梯度与方差按 Lipschitz 付费，后者用两根差。

## 4　光滑、平移和纤维熵

先用各正边同一光滑中心对称小核作右乘平均 \(U\mapsto U\omega\)，只取单位元任意小邻域内的支撑，再作全格平移平均，记结果为
\[
       V_j(U)=E_{\tau,\omega} T_j((U\circ\tau)\omega).
\]
固定格的作用连续，支撑可取得使任意这种右乘后 \(\rho\) 的密度比至多二。中心核保点规。卷积在型域和 \(L^2\) 逼近到足以同时保留有限个梯度、网档、NS67 及硬号误差的倍数上端，未假定它保持真律。平移后仍有 \(\sum V_j\le1\)，由 NS3 平移差得 \(E|V_j-I_j|^2\le C\Delta_j/X\)。

在 \(R\le w/8192\)，取 \(R\le r<2R\) 的二幂，平移后用最近的网心覆盖，每个网心至多付 \(Cr^4\) 次，除以 \(L^4\) 并用去权后的 NS66，得 \(\|Q_D V_j\|^2\le C A_j y^6/X\)。较大宽度用 NS67 和 \(y\) 的固定正下端。同步平移和右乘时，任意两份同纤维的输入与参考输入 \(U\) 都仅在同一只平移后盒内不同。故
\[
 \operatorname{osc}_{D_R(x)}V_j(U)\le
 \min\left\{Cy,\ E_{\tau,\omega}
   {\bf1}_{H_j((U\circ\tau)\omega)\ge (1-c_*)/2}\right\},\quad
 E_\rho(\operatorname{osc}_{D_R(x)}V_j)^{7+n}
   \le C_n y^{6+n} B_j'/X .                                       \tag{NS69}
\]
振幅指整条纤维上两任意值之最大差。先用 \(Cy\) 付 \(6+n\) 份，用例外概率付最后一份。此处若按硬号平移差收费，会丢掉 \(B_j'\) 的改进。

最后取 [EZ39](../physical-einstein170/BOX.md) 的平滑台阶 \(\Phi\)，\(2/3\) 以下为零、\(3/4\) 以上为一，两端用无限阶平坦的指数函数，使 \(\Phi,1-\Phi\) 的一切固定正次幂均光滑且 Lipschitz。令 \(w_j=\Phi(V_j)\)。由和上端得闭支撑互斥。梯度和方差按 Lipschitz 直接传递，误号用台阶余隙。补号在每点至多一个正号活跃，任意两点涉及至多两个，故梯度平方、两点差平方和振幅幂次的上端均可按各列相加。具体对任一正次幂，补号该幂等于 \(1-\sum_j[1-(1-\Phi(V_j))^p]\)。

在每条纤维用 [FO17](../physical-fisher159/README.md)，取指数 \(7+n\) 及 NS69 即得熵的第一上端。另对任意概率空间，\(0\le g\le1,\ t=E\sqrt g,\ V=\operatorname{Var}\sqrt g\)，有
\[
 \operatorname{Ent}(g)\le E[g\log(g/t^2)-g+t^2]
        \le C V\log(e/t)\le C V\log(e/V).                         \tag{NS70}
\]
零点按极限。首式由 \(s\log(s/t^2)-s+t^2\ge0\) 用于 \(s=Eg\)，第二式以 \(z=\sqrt g/t\)，用 \(z^2\log z^2-z^2+1\le C(1+\log^+z)(z-1)^2\)，在 \([0,2]\) 用连续延拓，以上用 \(z\le2(z-1)\)。末式用 \(V\le Eg\le t\)。逐纤维后再用凹性，代入方差上端 \(C A_j y^6/X\)。若 \(y\ge X^{-1}\)，此上端至少 \(cX^{-9}\) 且至多一，故只付 \(C(1+\ell)\)。若 \(y<X^{-1}\)，则 \(B_j'y^n\le C\Delta_j/X\le C A_j\)，用第一上端。补号同理。任意子盒集合 \(D\subseteq D_R(x)\) 由条件方差及熵的单调性得到。

## 5　固定裸格小盒的附加结论

为取 NS63，在最后的 \(\Phi\) 之前，把 \(V_j\) 送入 [EZ28–38](../physical-einstein170/BOX.md) 的同一套保真律正核及分块平移平均。此步沿用该文的作用尾界、局部换形和原限序下 \(\ell=o(\beta),\ \log L\asymp\beta\)。核的参数按固定 \(R_\circ\) 选，不随列改动。这里给出接入所需的逐项核对。

* 在 EZ30–38 用 \(e=A_j/X\)，\(A=e/L^2,\ B=A/\ell\)。现有 \(e\ge cX^{-3}\)，故 EZ30 仍可先取固定 \(K\) 使例外 \(o(B/L^4)\)，因为 \(\log X=o(\beta)\)。各预定固定半径 \(s\) 有 \(\sum_x\|Q_{D_s(x)}V_j\|^2\le C_s A\)，梯度平方至多 \(C B\)。这两项恰是 EZ33–38 所需的输入。平移平均后记为 \(V'_j\)，有
\[
 \|V'_j-V_j\|^2\le C A,\qquad
 \|\mathcal D V'_j\|^2\le C B,\qquad
 \|Q_{D_{R_\circ}(x)}V'_j\|^2\le C B/L^4 .
\]
* 五轮只把振幅及条件方差比较的半径放大预定常数 \(C_*\)。NS67–69 在 \(R+C_*\) 仍成立。对任何同纤维的输入，用相同的远块随机选择，近块差异只出现在扩大盒内。对每个参考输入，输出纤维振幅的期望控制新振幅。用 Jensen 和保真律积分，故 NS69 的矩界仍成立。全宽度方差由扩大盒外的预测先过核和 \(L^2\) 收缩得到。硬号误差多付 \(C A\)，仍在 NS62 内。
* 用 \(V'_j\) 过相同 \(\Phi\)。小盒在 FO17 的振幅项至多 \(C B_j' y^{6+n}/X\)。由 \(B_j'/A_j\le C X\)，固定 \(R_\circ\) 时 \(X\ell(R_\circ/L)^n=o(1)\)，故该项也满足 NS63。各列仍用同一正核，和上端、互斥及补号的论证不变。

例如在上述 \(7\) 至 \(15\) 票的假设下，对全表取固定比例原号，按 \(\Delta_j\) 和 \(A_j\) 一起删，保留 \(cX\) 列使 \(\Delta_j\le C/X,\ A_j\le C X^{-3/2}\)。归一 \(f_j=w_j/Ew_j\) 后，\(Ew_j\asymp X^{-1}\)，支撑质量同阶，故 \(D(f_j\rho\Vert\rho)=\log X+O(1)\)。由 NS62–63 逐根取 \(R=1\) 求和，
\[
 \|\mathcal D\sqrt{f_j}\|^2+\sum_{e'\ {\rm 正边}}d_{\{e'\}}(f_j)
       \le \frac{C}{X^{3/2}L^2\log X}.                            \tag{NS71}
\]
这只是原格真条件重抽和辅助型域的估计。三类物理校验及热时限序仍按[接口 §3](INTERFACE.md)。
