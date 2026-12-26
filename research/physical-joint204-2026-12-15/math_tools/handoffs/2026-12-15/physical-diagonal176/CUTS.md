# 一只原方盒的十六个法向与短弧算子

2026-12-17，XD1–13。第 176 轮 EX。这里只用同史热表、真实单面和 [B1、B11、B14、B17](../physical-bands140/README.md) 及其已列明的短时范围。保留 [PC1–2](../physical-count175/COUNT.md) 的普通 S1 无界支。后文的 \(C\) 作常数，报告写 \(Y\)。

## 1　原律、号和三种时间

在 [共同输入](../physical-stride168/INPUT.md) 的同一原提取上，\(u_n=2^nu_0\)，空间 \(u_n(4,8,32)\) 的首根归零热迹满足
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\,[K_n(1)K_n(3)/K_n(2)^2-1]=O(1),\qquad \ell=\log X .
 \tag{XD1}
\]
工作方盒四边 \(La_{\rm lat}=16u_n,\ 8\mid L\)。每根正边放单位三球 \(SU(2)\)，底测度为概率 Haar，负向取逆。每个正向基本面一次，\(\Re P\) 是实部半迹。令
\[
 S=\sum_p(1-\Re P_p),\quad d\rho=Z^{-1}e^{-\beta S}\,dU,\quad
 {\cal D}=\beta^{-1/2}d,\quad H_0={\cal D}^*_\rho{\cal D},\quad
                    v_0=XL^2\ell .
 \tag{XD2}
\]
\(U_v\) 为平稳原辅助扩散，半群 \(e^{-vH_0}\)。固定原支撑相、共同四体积减法、全 Gauss 迹、原标记与重数。先固定有限物理前缀、分点与精度，在充分晚参考外盒中取充分细相容格，再扩外盒，最后才增长物理层。所有集合、测试与条件积分先在有限格上选。普通结果只需 \(8\mid L\)，可同时按[斜切原对齐](../physical-slope119/README.md)取 \(64\mid L\)。\(X\) 未按裸格 \(L\) 的函数取任意对角极限。

在同一格取
\[
 {\mathscr N}=\{e_i:0\le i<4\}\cup
      \{e_i\pm e_j:0\le i<j<4\},\qquad t_d(x)=d\cdot x\bmod L.
 \tag{XD3}
\]
物理时间取 \(t_d/L\) 一周为一。普通法向的 \(A_d\) 是 [EC4](../physical-echo174/SETUP.md) 原号及其换轴，即在 \(-L/8,L/8\) 的两张完整原片读同一两端函数。\(d=e_0\) 时记 \(A\)。两片短弧 \(1/4\)，合看对面两片时四条缝各为 \(1/4\)。斜向的 \(A_d\) 见 §2。令 \(M_d\) 为号数，\(p_j^d=\rho(A_d=j)\)。在 \(v\) 的两个端点记
\[
 J_d=A_d(U_0),\quad K_d=A_d(U_v),\quad
 w^d_{jk}=\Pr(J_d=j,K_d=k),\qquad
 \mu^Y_{d,j}={\cal L}_\rho(Y\mid A_d=j).
 \tag{XD4}
\]
报告 \(Y\) 一律读原边，允许取整份连续数据。零质量条件律可任取。没有给 \(w\) 假设马尔可夫乘法。下文指数 \(\lambda\) 属于物理传递。插入时的实数倾斜参数与辅助时间 \(v\) 均不作物理热长。

## 2　真实斜缝，只移到空弧一次

沿 [S2–5、S8a](../physical-slope119/README.md) 和 [O2](../physical-orbit141/README.md)。对于 \(d=e_i\pm e_j\)，以 \(t=x_i,\ x=\pm x_j\) 取 \(u=t+x,\ z=x-t\)。层 \(u\) 长 \(L\)，切向 \(z\) 长 \(2L\)，每层切向格步为二。原周期生成元可写为 \((L,L),(0,2L)\)。故闭合有一道 \(B:z\mapsto z+L\) 的缝，\(B^2=I\)。旁向原边按层保留。仅在斜面分开一个 \(t,x\) 面的两半路径时用
\[
 \int e^{\sqrt\beta\,\xi\cdot a-\beta}
       e^{\sqrt\beta\,\xi\cdot b-\beta}\,d\gamma_4(\xi)
   = e^{-\beta(1-a\cdot b)},\qquad
 \xi\mid U\sim N(\sqrt\beta(a+b),I_4).
 \tag{XD5}
\]
两半同向从同一始点到同一终点，\(a,b\) 为单位四元数。每个拆开的面只插一次独立高斯。按[原格斜反射](../../2026-12-13/physical-shift87/DIAGONAL.md)，偶层间两步核为一层核与伴随之积。条件于端切片后开带按这些原面直接积分，连同未消去的时间键。取模号时只需起点离所报切片至多两格的原边。高斯既不置入 \(H_0\)，也不写入测试的原场报告。

普通及斜向都先用无缝圆。将正物理传递 \(T_t\) 的首根归零，记
\[
 c_d=\log\frac{{\rm Tr}T_1}{{\rm Tr}T_2},\qquad W_t=e^{c_dt}T_t,
 \quad W_t e_i=e^{t\lambda_i}e_i,\quad
 P={\bf1}_{\{\lambda\ge-1\}},\qquad X_d={\rm Tr}W_1 .
 \tag{XD6}
\]
本页 \(P\) 为全截面谱投影，可按 C5 只取平移不变部分，少 \(O(1)\) 维。核的零谱在正时记零。只在真实整步、斜向偶步上用逐点正性。由 B1 及 S2–5 后的斜短时核查，
\[
 \begin{gathered}
 0\le c_d\le C,\quad X_d=X+O(1),\quad
 {\rm rank}\,P=X+O(1),\quad \sum_{P}\lambda_i^2+
                    \left|\sum_P\lambda_i\right|\le C,\\
 \|W_t\|\le e^{c_dt},\qquad
 |{\rm Tr}W_t-X|+\|W_t-P\|_{\rm HS}^2\le C e^{C/t^3}.
 \end{gathered}\tag{XD7}
\]
第二行的最后一界仅用到固定正时和 \(t\) 为充分大固定常数乘 \(\ell^{-1/3}\) 的实际近邻。斜向沿未归零的无缝 \(D(t)\) 先用 \( {\rm Tr}D(2/j)\le Z(1/j;2,1,1)\) 及相邻节点凸性，正紧窗用 S3，校准只增 \(O(1/X)\) 的共同指数。此处没有索取 \(t\asymp\ell^{-4/3}\) 的短时迹。那种时间只用第一条算子范数界和真正的正核。

在任一固定正热长 \(g\) 及其相邻格步，任一切向平移 \(V\) 都有
\[
 \|W_g(V-I)\|_1\le C_g,\qquad
 \int W_{1-g}\,|W_g V-W_g|
       \le \|W_{1-g}\|\,\|W_g(V-I)\|_1 .
 \tag{XD8}
\]
第一项是迹范数，按 S3 或普通非零动量热权。第二项逐点乘积，按奇异向量展开并在两端各取绝对值。因而只要留一条固定正空弧，余下全部路径数据在放回斜缝时只付 \(O(1/X)\) 的 TV。将一整带单独沿切向移位，在它两侧的固定正隙各改一道缝也同阶，另一条缝在积分时留下保测平移，范数不变。用的是正原桥及一道空弧的迹范数，观测整圈时不能直接移除闭合缝。

无缝圆在两指定切口读 B11 的对称号 \(\widetilde A_d\)，斜向再给原场后按 XD5 取其条件众数 \(A_d\)，平票按固定顺序。可直接用 O2 修改前的薄层号。两对相隔半圈的辅助量给原场后独立，用另一对预测的错率由 B11 及 XD8 控在 \(C/X\)，故众数与切口号的错率也有此界。各方向都满足
\[
 \begin{split}
 &M_d=X+O(1),\quad \sum_j |p^d_j-1/M_d|\le C/\sqrt X,\quad
    \sum_{p^d_j<c_*/X}p^d_j=O(1/X),\\
 &\sup_{\tau\in G}\rho(A_d\ne A_d\circ\tau)\le C/X,\qquad
             G=(2\mathbb Z/L\mathbb Z)^4 .
 \end{split}\tag{XD9}
\]
上行由 B11 的平方误差与区间下界、众数及换缝的总误差得到，\(c_*>0\) 充分小。普通方向下行由 EC4。斜向的纯法向平移是偶层步，切向位移用对面一对作中介，只移本带并用 XD8。一般 \(\tau\in G\) 分解成这两种位移。比较原号与平移号时，两条各 \(1/4\) 的短弧之外总能留固定正隙。把缝挪过去后，在无缝提升内各短弧上的坐标至多再作一次切向半周移位。故两次比较都成立。只用偶子群，避开斜向一层步的标号问题。若沿用 O2 的例外字母，\(O(1/X)\) 的改号不影响 XD9，条件律的改变按真实号权付同一阶。

## 3　同时把大多数单片限制成一个主要方向

以下谱计算全在无缝圆。给定法向，暂去 \(d\) 下标。设
\[
 T_*=\delta\ell^{4/3},\qquad
 Q={\bf1}_{\{-T_*\le\lambda<-1\}},\qquad
 {\rm rank}\,Q\le C X^{1/4}.
 \tag{XD10}
\]
若 \(P\) 删去了 \(O(1)\) 个切向根，也把它们计入 \(Q\)。取实际 \(t\sim B_*\ell^{-1/3}\)。XD7 给
\({\rm rank}\,Q\le C+C\exp(2t T_*+C/t^3)\)。
先定充分大 \(B_*\)，再定充分小 \(\delta>0\)，即得 XD10。

用 [C5–7](../physical-label118/CIRCLE.md) 的单片划分，记乘法投影为 \(R_j={\bf1}_{\Omega_j}\)。与 [B14](../physical-bands140/README.md) 同样对齐两片号后，有
\[
 \begin{gathered}
 {\rm Tr}(R_j P R_j)=1,\quad
 \sum_j {\rm Tr}(R_j P R_j-(R_j P R_j)^2)\le C X\ell^{-4/3},\\
 \sup_{t}\Pr_{\rm free}\{\widetilde A\ne \mathfrak a(Z_t)\}
                      \le C\ell^{-4/3},\qquad
                 \mathfrak a(Z_t)=j\ \text{于}\ Z_t\in\Omega_j .
 \end{gathered}\tag{XD11}
\]
\(Z_t\) 指完整切片，斜向含高斯。无缝概率记 \(\Pr_{\rm free}\)。C5 只用 XD10、实际短步 \(1/T_*\le q\le2/T_*\) 的正核及窗内平方和。斜边际有高斯，取切口模长之和即可无原子重配。第一行的第二式正是 C6，因为 \(P^2=P\)，遗漏的积分为两端不在同一组的 \(|P(x,y)|^2\)。相隔固定正长的两份单片号由 C7 以 \(O(\ell^{-4/3})\) 失配。

为明确和现用两片号的对应，可在无缝圆把相隔半周的两份单片号各放在一条固定正宽带内。按 B17 及 B12 将联合律换成以 \(\widetilde A\) 为条件的两带乘积，TV 费用 \(O(1/X)\)。乘积下两份相同率至多第一份在每行的最大点质量，故从 \(\widetilde A\) 猜该单片号错率 \(O(\ell^{-4/3})\)。两先验离均匀 TV 都是 \(O(X^{-1/2})\)。这个猜法将均匀表推至距另一均匀表 \(O(\ell^{-4/3})\) 以内，漏掉的字母及重复的多余原像至多 \(O(X\ell^{-4/3})\) 个，保一代表后补成排列即可。最后用 B11 作任意法向平移。若两套字母数原差 \(O(1)\)，可补空号，第一行等式只对有分配的号用，空号直接删去。此证只在固定正宽上用 B17。

固定 \(a=1/64\)，令
\[
 S_j=R_j+\sqrt a(I-R_j),\qquad
 K_j=S_j W_b S_j,\qquad b\asymp1/r,\qquad
           1\ll r\le c_0\ell^{4/3}.
 \tag{XD12}
\]
\(b\) 为实际空段与报告带合计的一步长，\(c_0>0\) 依 \(b r\) 的固定正下界取足够小。存在一批好号 \(\Gamma\)，对每个这样的真实步长有
\[
 \boxed{\quad p(\Gamma^c)\le C\ell^{-4/3},\qquad
       1/2\le\kappa_j=\|K_j\|\le e^{c_d b},\qquad
       \|K_j|_{u_j^\perp}\|\le\kappa_j/2\quad (j\in\Gamma).\quad}
 \tag{XD13}
\]
\(u_j\ge0\) 为单位主向量。这是加权后的物理算子间隙，只在证明内使用。

证明取 \(P+Q\) 的全低投影。由 XD10–11 可删去 \(O(X\ell^{-4/3})\) 个号，使 \(R_j P R_j\) 的最大根至少 \(1-\epsilon\)，其余根之和至多 \(\epsilon\)，且 \({\rm Tr}(R_j Q R_j)\le\epsilon\)，取 \(\epsilon=1/128\)。实际上正收缩迹一时，最大根至少是根平方和。删号质量由 XD9 的一范界得到。主方向上的 Rayleigh 商至少 \(e^{-b}(1-\epsilon)\)。另一方面
\[
 K_j\preceq e^{c_d b} S_j(P+Q)S_j+ e^{-b T_*}I .
\]
中间正算子的非零根等于
\((P+Q)[aI+(1-a)R_j]\,(P+Q)\) 的非零根。去掉首根后最大值至多 \(a+2\epsilon\)，由 \(R_j(P+Q)R_j\) 的次根上端得出。取 \(c_0\) 使 \(e^{-bT_*}\le1/16\)，\(r\) 充分大使 \(e^{c_d b}\le2,\ e^{-b}\ge3/4\)。次根至多 \(1/8\)。核逐点非负，可将最大 Rayleigh 向量取绝对值。这样只压住短时算子的次根，允许其余根的平方和随层增大。
