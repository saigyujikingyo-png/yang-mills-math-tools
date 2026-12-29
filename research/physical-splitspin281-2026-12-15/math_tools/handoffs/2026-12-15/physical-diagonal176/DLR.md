# 无需先找号的重抽检验，允许绕完整个物理时间圆

2026-12-17，XD104–120。沿 [XD1–9](CUTS.md)、[XD30–32](ADAPTIVE.md)、[XD45–60](CROSS.md)。本页不使用短弧倾斜 XD10–29。报告改为**能否保住指定号或中心商号**，此时可以直接去掉报告须位于同一时间窄带的限制。末节另给仅用平衡相关量的充分检验。

## 1　把插入一次重抽的损失写成原场距离

给一批原边，起点集合记为 \(E\)，也可只读其中一部分原边。令 \(K_E\) 为冻结这些原边、按原条件律重抽其余原边。给冻结值，余下各正边仍以概率 Haar 为底，密度按 XD2，每个碰到未冻边的原面只出现一次。全冻面因子在条件归一化时约去。这个通道在 \(L^2(\rho)\) 上是条件期望投影。以下所有核从左到右作用于场，\([\rho H]\) 指保留原场与经核 \(H\) 后的终场的联合律。

令 \((B,R)\) 取下列任一对，\(d\) 可为任一普通或斜法向。
\[
 \begin{array}{c|c}
  B & R\\ \hline
 F_d & R_d\\
 Q_{d|e}=F_d/\langle C_{\bar e}\rangle&
                T_{d|e}=R_d(I+C_{\bar e})/2 .
 \end{array}
 \tag{XD104}
\]
\(R_d\) 按 [O1](../physical-orbit141/README.md) 先冻结中心 \(-1/8,1/8\) 两片附近的原边、重抽其余，再冻结 \(3/8,5/8\) 两片附近的原边、重抽其余。斜层按原正边起点到给定层至多两格，必要时加一格。始终使用真实闭合格。由 O2 或 XD52 前后的商构造，\({\rm TV}([\rho R],[\rho\Pi_B])\le C/X\)。\(\Pi_B\) 按给 \(B\) 后的原律重抽整场。实际操作全用右栏。

对任意保 \(\rho\) 的核 \(H\)，定义
\[
 \mathcal L(R,H)={\rm TV}([\rho R],[\rho R H R]).
 \tag{XD105}
\]
有
\[
 \boxed{\quad
   |\mathcal L(R,H)-\Pr_{[\rho H]}(B(U)\ne B(U'))|\le C/X .
 \quad}\tag{XD106}
\]
先将左右共三处 \(R\) 换为 \(\Pi_B\)。带初场的 TV 对右乘概率核收缩，左乘保测核也收缩，因为可以按其反向条件核补初场。故三处各付 \(O(1/X)\)，常数与 \(H\) 无关。记
\(\rho_j=\rho(\cdot\mid B=j)\)，\(p_j=\rho(B=j)\)，
\(r_{jk}=\Pr_{[\rho H]}(B(U)=j,B(U')=k)\)。换后两律分别为
\[
       \sum_jp_j\rho_j\otimes\rho_j,\qquad
       \sum_{j,k} r_{jk}\rho_j\otimes\rho_k .
 \tag{XD107}
\]
各格支撑互斥，\(r_{jj}\le p_j\)，故距离恰为 \(\sum_{j\ne k}r_{jk}\)。这一步不需 \(H\) 自伴。包括真实辅助半群 \(P_s\)、原轴互换及任意保测重抽。

特别取 \(H=K_E\)，记所报原边为 \(Y_E\)，向量 \(I=e_{B(U)}\)。由给 \(Y_E\) 的前后两份号条件独立，
\[
 \epsilon(R,E):=\mathcal L(R,K_E)
       =1-E\sum_j\Pr(B=j\mid Y_E)^2+O(1/X)
       =\|I-K_E I\|_2^2+O(1/X).
 \tag{XD108}
\]
右端任一表达式校准左端。左端的**定义**只需给定基本作用、冻结位置、中心截面和几次条件积分，未使用寻找标签的程序。初末律间的 TV 可按逐细有限箱取上确界。若要证其小，仅给若干粗箱的小差还不够，须有上界。末节用相关量给另一条可由下端见证的路线。

## 2　把保号能力转给同一辅助路径

XD9、45 给 \(\|I-\Pi_G I\|_2^2\le C/X\)。写
\[
 I=(I-\Pi_G I)+\Pi_G(I-K_E I)+\Pi_G K_E I .
\]
以 \(m(H_0)=\sqrt{1-P_s}\) 左乘。第一项由平移，第二项由收缩及 XD108，末项由 XD31 的伴随。各分量平方求和只用 \(\|I\|_2=1\)。故
\[
 \boxed{\quad
 \sqrt{\Pr(B(U_0)\ne B(U_s))}
       \le\sqrt{\epsilon(R,E)}+8\sqrt{b_s(E)}+C/\sqrt X .
 \quad}\tag{XD109}
\]
左侧也等于 \(\sqrt{\mathcal L(R,P_s)}+O(1/\sqrt X)\)。这里 \(b_s\) 为 XD30，用到的原边起点若只占一部分，直接按对应上集估计。对给定 \(R\) 可在右侧取所有 \(E\) 的下确界。\(B\) 的辅助错号只看两端，XD73–74 另给平滑向量的全路读法。没有把中间重抽 \(K_E\) 当作原扩散的一步。

设
\[
 E\subset\bigcup_{\alpha=1}^k
    \{\,|t_{f_\alpha}-a_\alpha|\le w,\,
          |t_{g_\alpha}-b_\alpha|\le w\,\},\qquad
 f_\alpha,g_\alpha\in{\mathscr N},\quad f_\alpha\ne g_\alpha .
 \tag{XD110}
\]
**无需任何一行是 \(d\)，也不必有公共法向。** XD40 的计数逐管成立，费用取最大表后不超过总和。因此 \(b_s(E)\le C k[D_*^{-2}+s/(L^2D_*)]\)。给定 \(d=e_0\)，若 \(D_*/\sqrt k\to\infty\)，则
\[
 \boxed{\quad \epsilon(R_d,E)\le 1/4-\kappa
       \quad\Longrightarrow\quad m_A\ge c_\kappa L^2D_* / k .\quad}
 \tag{XD111}
\]
在 \(s=m_A\) 用 XD45 的两端改号即可。无 EW89 加细要求。还允许按 XD41 使用线、点及其加厚邻域，此时只需 \(k\rho_*^m=o(1)\)，下端改为 \(c_\kappa L^2/(k\rho_*^{m-2})\)，\(m=3,4\) 仅在此处表示余维。

若 \(E\) 被一条横向壁包住，XD51 可能使全号检验吃亏。现在只看 XD104 第二行。取 XD55 同一行的三个方向，把一份 \(E\) 依对应坐标置换搬运成三份，静态距离和容量均相同。若两个 \(F_d\) 不同而三个商号全相同，XD55 末行不可能，前两行只余 XD57 的奇偶二点轨道。由 XD56 和三项求并，
\[
 \begin{split}
 \Pr(A(U_0)\ne A(U_s))
    &\le b_*+3\left(\sqrt{\epsilon(T_{d|e},E)}
                            +8\sqrt{b_s(E)}+C/\sqrt X\right)^2
                      +O(X^{-1/2}),\\
 b_*&=1/10\ \text{于前两行},\qquad b_*=0\ \text{于末行}.
 \end{split}\tag{XD112}
\]
故在 XD110 同一预算上，
\[
 \boxed{\quad
 \begin{array}{ll}
 \epsilon(T_{d|e},E)\le 1/20-\kappa&\text{前两行任一代表},\\
 \text{或 }\epsilon(T_{d|e},E)\le 1/12-\kappa&\text{末行任一代表}
 \end{array}
 \quad\Longrightarrow\quad m_A\ge c_\kappa L^2D_*/k .
 \quad}\tag{XD113}
\]
这些阈值和 XD59 使用不同静态量。例取 \(d=e_0,\ e=x-y\)，可留
\[
         |x-y|\le w,\qquad
                 (|z|\le w\quad\text{或}\quad |x+y|\le w).
 \tag{XD114}
\]
两管都绕完整个物理时间圆。第一管可走 \(x,y\) 交替绕圈，第二管可走 \(z\) 绕圈。中心 \(x+y\bmod2\) 的确可对整份报告隐藏。对另两根坐标置换重复，无须把三个报告的原边在同一步冻结。若原 \(m_A\le C_0 v_0\)，且 \(D_*\gg kX\ell\)，则上述三种原场距离在各自适用范围内必须至少为 \(1/4,1/20,1/12\) 减 \(o(1)\)。结论涵盖原场条件室的全部关联。

## 3　只用平衡测量的另一种充分检验

这里用一组有界读数同时衡量物理时隔的相关强度和它能分辨的方向数。取 \(d=e_0\)，普通 \(F=F_d\)。先取只读一条 XD87 窄带的向量 \(Y\)，\(\|Y\|\le1\)，亦可用 XD92 的固定多带，但须整组与半周移位后的整组有固定正间隔。定义
\[
 r=E\langle Y(U),Y(U\circ\tau)\rangle,\quad
 b=E_{U,\widetilde U\ {\rm 独立}}\langle Y(U),Y(\widetilde U)\rangle^2
                 ={\rm Tr}\,\Sigma^2,\qquad
 \Sigma=E[Y\otimes Y],\quad \tau=(L/2)e_0 .
 \tag{XD115}
\]
第一项取同一场，两份独立场只在第二项计算静态边缘重叠。把 \(M_j=E[Y\mid F=j]\) 的各分量视为 \(L^2(\rho)\) 的列，算子 \(D\) 由这些列构成。令 \(\mathcal K=DD^*\)，\(T=\Pi_F P_s\Pi_F\) 限在号空间。由 XD67、97 的向量版，\({\rm Tr}\mathcal K=r+O(1/X)\)。因为 \(D^*D=E[M_F\otimes M_F]\preceq\Sigma\)，有
\({\rm Tr}\mathcal K^2\le{\rm Tr}\Sigma^2=b\)，可将差写成 \(\operatorname{Tr}((\Sigma-D^*D)(\Sigma+D^*D))\ge0\)。由 XD93 和 \(0\preceq T\preceq I\)，
\[
 \begin{split}
 r-C[\varepsilon_{\rm av}+b_s(E)+1/X]
 &\le {\rm Tr}(T\mathcal K)
 \le \sqrt{b\,{\rm Tr}(T^2)}\le \sqrt{b\,{\rm Tr}T},\\
 \Pr(A(U_0)=A(U_s))&={\rm Tr}T/M_d+O(X^{-1/2}) .
 \end{split}\tag{XD116}
\]
第二行在归一号指标基中取对角，真实概率按 \(p_j\) 加权，均匀误差用 XD45，最后换回原号。

还可按八个横向电角色 \(\chi\) 分开取不同的 \(Y_\chi,E_\chi\)，含平凡角色。每个向量的各分量都在该角色下，未使用的角色直接略去。相应 \(D\) 列在正交角色子空间中，XD116 的迹上端可各自只按该子空间计。记实际按 XD115 得到的值为 \(r_\chi,b_\chi\)。于是
\[
 \boxed{\quad
 \Pr(A(U_0)=A(U_s))\ge
   \sum_{\chi:b_\chi>0}
     { (r_\chi-C[\varepsilon_{\rm av}+b_s(E_\chi)+1/X])_+^2
                  \over M_d b_\chi}
       -O(X^{-1/2}) .
 \quad}\tag{XD117}
\]
若每个使用的 \(r_\chi\ge r_*>0\)，每份 \(E_\chi\) 各自有至多 \(k\) 条 XD110 管的覆盖，宽度仍满足 XD92 的读带条件，且 \(D_*/\sqrt k\to\infty\)，则
\[
 \boxed{\quad
     \sum_\chi {r_\chi^2\over X b_\chi}\ge 3/4+\kappa
       \quad\Longrightarrow\quad
                    m_A\ge c_{\kappa,r_*} L^2D_*/k.
 \quad}\tag{XD118}
\]
一组任意向量不分角色也可单独用同一式。若有 \(X\) 个近等质量的事前物理读数格，令 \(Y\) 是格号单位向量，则 \(b\) 为边缘碰撞率，\(r\) 为半周同格率。\(Xb\to1\) 时，\(r>\sqrt3/2\) 且留固定余量就够。此例的格号是测试函数自行定义的输出，完全无须与 \(A\) 先对齐。单个实数读数一般不能分辨 \(X\) 个方向，因此 XD101 的正信号本身不足以推出 XD118。

还可去掉廉价读数的时间带限制。取任意 \(\|Z\|\le1\) 的整场参照向量，用 \(D_Z\) 表示 \(E[Z\mid F]\) 的列。对只读任意 \(E\) 的 \(\|Y\|\le1\)，给
\[
   a=E_{[\rho R_d]}\langle Y(U), Z(U')\rangle,\qquad
   h=E_\rho\|\Pi_G Y\|^2,\quad
   b_Z=E\langle Z(U),Z(\widetilde U)\rangle^2 .
 \tag{XD119}
\]
\(b_Z\) 同样用两份独立原场。把 \(R_d\) 换成 \(\Pi_F\) 付 \(O(1/X)\)。把 \(Y\) 换成 \(\Pi_G Y\)，可把平均移到 \(E[Z\mid F]\) 一端，XD9、45 及范数有界给 \(O(1/X)\) 的一范费用。再在内积中把 \(\Pi_G Y\) 换成 \(P_{s/2}\Pi_G Y\)，误差由 XD93 首行和 \((1-e^{-x/2})^2\le1-e^{-x}\) 控在 \(8\sqrt{b_s(E)}\)。故当 \(h b_Z>0\) 时，
\[
 \begin{split}
 |a|-C/X-8\sqrt{b_s(E)}
      &\le \sqrt h\ \|P_{s/2}D_Z\|_{\rm HS},\\
 \boxed{\quad
 \Pr(A(U_0)=A(U_s))\ge
    { (|a|-C/X-8\sqrt{b_s(E)})_+^4\over M_d\,h^2 b_Z}
              -O(X^{-1/2}).
 \quad}
 \end{split}\tag{XD120}
\]
末步将 XD116 的迹 Cauchy 用于 \(\mathcal K_Z=D_ZD_Z^*\)。\(h=0\) 时第一行仍成立。也可对正交角色直接相加。若 \(|a|\) 有固定正下端且 \(a^4/(Xh^2b_Z)>3/4\) 留固定余量，只须 XD110 的覆盖和 \(D_*\gg\sqrt k\) 就得 XD111 同阶下端。此式只用一次真实原边重抽及平衡相关，无需估计整个 TV 上端。
