# 送原动力学的同批平台

本页只传出可供一次原更新检验的输入。物理热时间与辅助更新始终分开。沿[原提取](../../2026-12-12/physical-rg83/INPUT.md)、[共同记号](../physical-stride168/INPUT.md) 和 [QT31–38](../physical-quarter169/SLOW.md)，四维基本表示 \(SU(2)\) 各向同性单面 Wilson 作用，正边概率 Haar，球度量，\(\Re\) 半迹，\(\mathcal D=\beta^{-1/2}d\)，\(\log L\asymp\beta\)。\(u_n=2^n u_0\)，\(X\) 读空间 \(u(4,8,32)\)，同史工作圆四边 \(L a_{\rm lat}=16u\)，\(8\mid L\)。保留指定相、完整 Gauss、中心与电通量、重数、实际整数步及共同四体积减法。先固定有限物理前缀、带数、几何及精度，按原序加细相容格、取充分晚的外盒，最后增长物理层。以下均为已具 [B1、11、12](../physical-bands140/README.md) 的普通 S1 无界支上的条件推导。

## 1　合并号后只收一次例外费用

任取固定 \(0<\gamma<1\)，令 \(J=\{j:\delta_j\le X^{-\gamma}\}\)，\(\bar A=A{\bf1}_{A\in J}\)，零号为合并的全部原号。用 [NS42](PROFILE.md) 的 \(K_j\) 及[原短号表 NS5](CAPACITY.md) 定义
\[
 \begin{split}
 \mathcal H_J&=\sum_{j\in J}K_j/l_j,\qquad
 \#J^c\le C_m X^\gamma,\qquad \Pr(\bar A=0)\le C_m X^{-1+\gamma},\\
 \mathcal H_J&\le
       \frac{C_{m,q,\gamma}}{\log X}
             \left(\sum_{j\in J}B_j+X^{-\gamma(q-1)}\right).
 \end{split}                                                       \tag{NS54}
\]
若采用 [NS48–51](ENDPOINTS.md) 的多数票条件，括号中的 \(\sum_{j\in J}B_j\) 还可换成 \(\mathcal R_X\)，常数允许依赖该处固定几何与指数。无须假定两者之一优于常数。

存在同一张点规、全平移不变的光滑表 \(h_j\in[0,1],j\in J\)，闭正支撑两两不交，使
\[
 \boxed{\quad
    \rho\{\exists j\in J:\ h_j\ne{\bf1}_{\bar A=j}\}\le C_m'/X,
    \qquad \sum_{j\in J}\|{\cal D}h_j\|^2
              \le \frac{C_m'\mathcal H_J}{XL^2}.
 \quad}                                                          \tag{NS55}
\]
常数 \(C_m'\) 也可依赖 \(q,\gamma\)。证明先用 NS45 的试量。NS34 及 NS44 给整表的未归一平方误差 \(C_m'/X\) 和上式的导数费用。先在整表上作点规和全平移平均。梯度费用不增，平方误差用 NS3 的 FO1 项。给定有限格后用时长充分短的原标量热流光滑化，收缩型能并保持对称性，近似误差可小于 \(1/X\)。最后作 NS34 后的互斥台阶。零向量和各独热向量的固定邻域均为常值，邻域大小和雅可比算子范数与维数无关。由 Markov 得 NS55。此处在 \(\bar A=0\) 上要求**所有**正号都等于零，例外概率没有加上被删质量。

## 2　热浴与总壳接口

按 [OD51](../physical-order166/README.md) 和 [QT37](../physical-quarter169/SLOW.md) 取 \(t_0=\max(1,2\log(1+\beta)/\tau)\)，\(\tau\) 用该处固定低窗。令 \(v=e^{-t_0H_0}h\)，对全部正边单位率的单份完整热浴生成元 \(G_{\rm hb}\) 有
\[
 \sum_{j\in J}\langle v_j,G_{\rm hb}v_j\rangle
     \le C(1+\beta e^{-2t_0\tau})\sum_j\|\mathcal D h_j\|^2,\qquad
 E|v-h|^2\le t_0\sum_j\|\mathcal D h_j\|^2 .
\]
前一式只调用上游的比较，未从原热迹推出。由 \(t_0/L^2=o(1),\ \mathcal H_J=O(1)\)，后一式至多 \(C/X\)。因 \(v_j\ge0,\sum v_j\le1\)，取固定 Lipschitz 角函数 \(\varphi\) 从 \(2/3\) 的零增至 \(3/4\) 的 \(\pi/2\)，区间外常值。令 \(s_j=\sin\varphi(v_j)\)，\(s_0=\cos\varphi(\max_j v_j)\)。欧氏 Lipschitz 常数与维数无关。用一次重抽的两根差平方得
\[
 \boxed{\quad
    \sum_{j\in J\cup\{0\}}s_j^2=1,\quad
    \Pr(s\ne e_{\bar A})\le C/X,\quad
    \sum_{j\in J\cup\{0\}}\langle s_j,G_{\rm hb}s_j\rangle
          \le C\mathcal H_J/(XL^2).
 \quad}                                                          \tag{NS56}
\]
\(E s_j^2\le C/X\) 于 \(j\ne0\)，而 \(E s_0^2\le C X^{-1+\gamma}\)。可接同期 [XC4–6](../physical-exchange170/SHELL.md)，把该处的单份梯度费用替换为 \(C\mathcal H_J/(XL^2)\)，按原二号全表比较时被删质量上端改为 \(C X^{-1+\gamma}\)。固定方向和末端换序仍按原双副本核逐项处理。NS56 本身既不要求给总作用量条件化，也没有从整体热浴上端推出每一张壳的谱上端。

## 3　物理反查

* **紧圆及三色自由 Maxwell。** 沿 [B §8](../physical-bands140/README.md)。紧 \(U(1)\) Wilson 取 \(\beta=B_0\log(1/a_{\rm lat}),B_0>8\)，先固定盒再连续化，平坦角的发散不能消去磁模的严格热迹亏损，故不满足本页的普通 S1。固定耦合三份 Maxwell 保留整数通量，热边 \(\varrho x\)，固定 \(Z\) 后让 \(x=Y\to\infty\) 的通量三迹比趋 \(64/27\)，固定 \(Y,Z\) 只增 \(x\) 的热迹有有限极限。纵向第一波给 \(YE_\gamma=2\pi Y/x\)，两个限序分别为 \(2\pi\) 和零。四轴同比放大另计。自由模型没有非阿贝尔有序色括号。
* **含物质共形对照。** 若四边同比放大时来自同一个含真空与正能级的有限极限热表，则三迹严格 Cauchy 且 \(X\) 有界。等边伴随 \(N_f=2\) Banks–Zaks 候选只作条件对照，不预判其红外相。热 \(\mathcal N=4\) 或含物质行列式还改变纯规作用或可用边界，不能套入本页的单面热桥。
* **三维 Ising 临界。** 固定临界热边 \(Z_c\) 使 \(Z_c/u_n\to0\)。[C39](../physical-cross118/README.md) 在固定厚度、截面积发散时的衰减没有给厚度同时趋无穷的统一常数。临界慢模没有被 NS55–56 排除。
* **高斯与裸耦合。** [自由常模反查](../physical-einstein168/CONTROL.md) 在 \(m_{\rm G}^2=1/(XL^2)\) 时给 OU 能量 \(m_{\rm G}^2\)，两片损失 \(J_L/X\,(1+O(X^{-1}))\)，\(J_L=7/192-1/(12L^2)\)。两正权异根 \(F(t)=\sum_i a_i e^{-2\lambda_i t}\) 的 \(-(\log F)'/2\) 导数为 \(-2\,{\rm Var}_{a,t}\lambda<0\)。自由最小非零动量符号 \(4\sin^2(\pi/L)\ll1/\beta\)，不能先添裸 \(1/\beta\) 再将其作物理平方质量。NS1 的 \(\beta^{-1}\) 正是 \(\mathcal D\) 平方的归一，不能在 NS44 再省一次。若回到[原 (58)](../physical-stride168/INPUT.md)，仍要保留乘子导数和全部有序色括号的混合抵消。

## 4　在对数时长触发检测时，必须有正比例原号

设 \(Z_*=XL^2,\ \ell=\log X\)。以下 \(T\) 用 \(Z_*\) 作单位，\(p(T)\) 是 \(H_0\) 扩散走 \(T Z_*\) 后的真号错配率。\(\Gamma_s\) 用原 (29) 任一整色核的整数步数 \(s\)，扣掉末端换序。这里回到原号，不把合并零号当作测量目标。

取**固定** \(A_0\ge1\)，置
\[
 J_0=\{j:\delta_j\le A_0/X\},\qquad
 H=\sum_{j\in J_0}K_j/l_j,\qquad
 \mathcal K_{\rm tot}=\sum_{j\in J_0}K_j .
\]
\(H\asymp \mathcal K_{\rm tot}/\ell\) 对固定 \(m,q,A_0\) 成立。由 NS43 取 \(R=XT,d_*=A_0/X\) 得
\[
 \boxed{\quad
   p(T)\le C\left(A_0^{-1}+T H\right),\qquad
   1-\Gamma_s\le C'\left(A_0^{-1}+(s/Z_*)H\right)\quad(s\ge1).
 \quad}                                                          \tag{NS57}
\]
首式 \(XT\ge2\)，小时间用 \(p(2/X)\) 的上端和单调性。系数不随 \(A_0\) 变动，固定 \(A_0\) 后取充分大 \(X\)。第二式可由 [QT35](../physical-quarter169/SLOW.md) 的 \(1-\Gamma_s\le C p(s/Z_*)\) 直接得到。第一式亦可用 NS55 的表误差加上被删质量 \(C/A_0\) 证明。确实，NS55 的证明只要求 \(J\subset\{\delta_j\le1\}\)，在 \(J_0\) 中仍用实际费用 \(H\)，不需要 NS54 的固定幂估计。

更长时间须避免减性被删质量。对固定充分大的 \(A_0\)，有
\[
 \boxed{\qquad \Gamma_s\ge c\exp(-C s H/Z_*)\qquad(s\ge0).\qquad}  \tag{NS58}
\]
核对如下。先在 \(J_0\) 用 NS55 的光滑平台，再删去
\[
     \|h_j-I_j\|^2>D/X^2\quad\text{或}\quad
        Z_*\|\mathcal D h_j\|^2>D H/X
\]
的列。平方误差总和为 \(O(1/X)\)，因互斥平台与独热表每场至多两列不同，梯度总和用 NS55，故再损 \(O(X/D)\) 列。固定足够大的 \(D,A_0\) 留下至少 \(cX\) 个原号。同一原系数球上取 \(\mathsf H_j=h_j/\sqrt{p_j}\)，由互斥性
\[
 \|\mathsf H-\mathsf A\|_{\rm op}^2\le C/X,\qquad
 \|\mathcal D\mathsf H\|_{\rm op}^2\le C H/Z_* .
\]
投影到 \(H_0\le\tau\) 得 \(\mathsf H^o\)，高部损失 \(O(H/(\tau Z_*))\)。用 OD51，\((\mathsf H^o)^*G_{\rm hb}\mathsf H^o\preceq C H/Z_*\)。按 QT33–34，原两副本反对称等距表 \(B\) 及其 \(\mathsf H^o\) 替代 \(B^o\) 因而有
\[
 \|B-B^o\|_{\rm op}^2\le C/X,\qquad
 (B^o)^*(I-T_C)B^o\preceq C H/Z_* .
\]
\(T_C\) 是同一整色的原 (29)。在 \(I-T_C\) 的谱上删 \(D' H/Z_*\) 以上部分，原组合损失至多 \(C/X+C/D'\)。另在**原表**上用 [SC4](../physical-scales159/README.md) 扣整个固定空间，至多再损 \(C X^2e^{-c L^4}\)。\(H>0\) 因 NS41 的正余量且集合非空。固定大 \(D'\) 后剩下的 \(B\) 组合在 \([1-D'H/Z_*,1)\) 有统一正平方下端。按原总号对数求迹，保留的好号对占固定比例，其他项非负，即得 NS58。这里没有用整壳隙，也没有把单份估计认作换序正票。

**触发条件。** 在同一子列，以下任一项成立即可。常数 \(c_0,C_0,\kappa>0\) 固定。

1. 有 \(T\le C_0\ell\) 使 \(p(T)\ge c_0\)，或 \(s\le C_0 Z_*\ell\) 使 \(1-\Gamma_s\ge c_0\)。
2. 有 \(s\le C_0 Z_*\ell^2\) 使 \(\Gamma_s\le C_0 X^{-\kappa}\)。

第一项先选 \(A_0\) 消去 NS57 的常数误差，第二项直接由 NS58 取对数。两种情形都要求 \(H\ge c/\ell\)，故 \(\mathcal K_{\rm tot}\ge c'\)。用 \(K_j\le C_m\delta_j,\sum_j\delta_j\le C_m\) 删除 \(K_j<c''\delta_j\) 的号，仍有
\[
 \boxed{\quad
   \#\{j:\ M^{-1}\le\delta_j\le A_0/X,\ K_j\ge c''\delta_j\}
                             \ \ge\ c'''X .
 \quad}                                                          \tag{NS59}
\]
这加强了只在 \(T=1\) 假设 \(p_*\gtrsim1/\ell\) 时 NS47 的 \(X/\ell\) 个号。选 [NS48](ENDPOINTS.md) 的票数和外事件，仍可再保留正比例原号共用一个 \(h\)。同一批号同时满足 NS47 的逐层损失及 NS53 的两边真实事件，后者对**每个号、每一边**都有 \(c/X^2\) 下端及 \(C/X^2\) 上端，上端直接用 \(E Y_{hj}\le C\delta_j/X\)。原始两片可见性亦可用 NS12 在此批上核对，因 \(B_j\le C_m\delta_j\)，直接用 NS10 即可。

若反过来对某固定的上述几何、指数和两边检验，任何固定 \(A_0,c''>0\) 都没有正比例号通过 NS59，便有 \(\sum_{J_0}K_j=o(1)\) 对每个固定 \(A_0\) 成立。先固定 \(A_0\) 取层限，再放大 \(A_0\)。NS57 给出
\[
      p(C_0\ell)\longrightarrow0,\qquad
      \sup_{s\le C_0 Z_*\ell}(1-\Gamma_s)\longrightarrow0 .
\]
而 NS58 在一个充分大固定 \(A_0\) 上已能给
\(\inf_{s\le C_0 Z_*\ell^2}\Gamma_s\ge X^{-o(1)}\)。
上述推论是条件性的，未声称原场满足触发或否证条件。
