# 逐面改进 (59) 的常数

[EX1–6](SLICE.md) 已复核起点版 (59)。下面保留单面 Hessian 的四元数结构，再从中点移回起点。令 \(u,w=\chi u\) 为共同输入的同一正窗方向，\(m=\|u\|^2,\ g=\langle u,\chi u\rangle\)。下列 \(o(m)\) 均能以不依赖所选方向的 \(o(1)m\) 上控。得到
\[
 \boxed{\quad
 {1\over\beta}E_\rho\sum_{e,g'}{\rm dist}_2(x_e,x_{g'})^2
           |\nabla_{g'}w_e|^2
 \le {\pi^2\over2}\left(3m+{3\sqrt{10}\over5}(m-g)\right)+o(m).
 \quad} \tag{EX31}
\]
此处 \(g'\) 是输入边，\(g\) 是质量。证明只需谱上的固定上端 \(b\)，也适用于[ST5](../physical-stride168/WINDOW.md) 的 \(v\)。式子还给出同一个方向上两片误差和时间矩的联合限制，见 EX36–42。

## 1　每张面只完成两个平方

给一根轴 \(\nu\) 指作时间。沿时间面的循环顺序把四个有向速度搬到首点，依次为 \(a_1,b_1,a_2,b_2\)，\(a\) 为时间边、\(b\) 为空间边。可先把时间边作为起边，逆向及基点变换保持单面作用。若 \(P=c+s\) 是面四元数，\(s=\Im P\)，令 \(M v=cv+v\times s\)。由 [WF21](../physical-forms162/README.md)，有序 \(i<j\) 的异边 Hessian 配对为 \(\langle v_i,M v_j\rangle\)。这是因 \([v_i,v_j]=2v_i\times v_j\)，混合块在二次型出现两次。两张空间边的乘子差平方归一为一，四个混合对各为 \(1/4\)，两时间边为零。该面在 EX1 的势差贡献为
\[
 \begin{split}
 D_\nu(p)&=-R-\tfrac14\langle a_1,M(b_1+b_2)\rangle
                  -\tfrac14\langle a_2,M^\top b_1+M b_2\rangle,\\
 R&=\langle b_1,M b_2\rangle,\qquad
 S_p=|b_1|^2+|b_2|^2,\quad T_p=|a_1|^2+|a_2|^2 .
 \end{split}
\]
用 \(M^\top M=I-ss^\top,\ M^2=2cM-I+ss^\top\)，可直接展开
\[
  |M(b_1+b_2)|^2+|M^\top b_1+Mb_2|^2
       =2 S_p+4cR-2\sum_i(s\cdot b_i)^2.
\]
对两时间边分别配平方，任意 \(t\ge1/16\) 有
\[
 \boxed{\quad
 D_\nu(p)\le t T_p+{S_p\over32t}
       -\left(1-{c\over16t}\right)R
 \le t T_p+\left({1\over2}+{1-c\over32t}\right)S_p .
 \quad} \tag{EX32}
\]
第二步用 \(|R|\le S_p/2\)。这条对全部格场成立，未将 \(B\) 当正矩阵。反号或对调一个 \(M,M^\top\) 会破坏平方恒等式。

## 2　活跃面只收空间边

置 \(\lambda_p=\max_{e\in p}\chi_e\)。若 \(\lambda_p>0\)，[SU13](../physical-screen165/README.md) 给 \(|1-P|\le C\beta^{-1/6}\log\beta=o(1)\)。另有
\[
 \beta^{-1}\|\nabla w\|^2+
    E_\rho\sum_p|C_p(w)|^2=o(m),\qquad
 E_\rho\sum_p\lambda_p^2 |C_p(u)|^2=o(m).
 \tag{EX33}
\]
确实 [PF12](../physical-force163/README.md) 在正窗给
\(\mathfrak h(w)\le C[b/Z_*+R_0^{-2}+\beta^{-5/4}\log^2\beta+O(\beta^{-10})]m\)，这里 \(R_0\) 是 SU15 共同档半径，配置导数与力坏根用 EX3 后的估计。按 WF21 展开 \(\mathfrak h(w)\)，活跃面上半迹 \(1-o(1)\)，括号项按 \(|s|\sum_{e\in p}|w_e|^2\) 支付，得第一式。第二式用 \(|\lambda_p-\chi_e|\le C/R_0\)，逐面仅四根。没有删去配置导数，亦没有把结论乘 \(\beta\)。

给 \(\lambda_p D_\nu(p)\) 中的 \(M\) 换成 \(I\) 时，按有界面度总误差为 \(o(m)\)。换后右侧精确为
\[
 \tfrac12 S_p-\tfrac14|b_1+b_2|^2
                -\tfrac14\langle b_1+b_2,C_p(u)\rangle .
\]
最后一项乘 \(\lambda_p\) 后由 EX33 和 Cauchy 得总误差 \(o(m)\)。这才允许在加权的活跃部分不收时间边。其余 \((1-\lambda_p)D_\nu(p)\) 用 EX32。记 \(D_\nu=E_\rho\sum_{p\ni\nu}D_\nu(p)\)，有
\[
 D_\nu\le \sum_{e\perp\nu}E_\rho\chi_e |u_e|^2
       +6t\sum_{e\parallel\nu} E_\rho(1-\chi_e)|u_e|^2
       +\sum_{e\perp\nu} E_\rho (1-\chi_e)|u_e|^2
          \left[1+{\sum_{p\supset e,\ p\ni\nu} k_p\over32t}\right]
       +o(m).
 \tag{EX34}
\]
每空间边两面，每时间边六面。传回正边时 \(\lambda_p-\chi_e=O(1/R_0)\)。式中 \(E_\rho\) 收整个后续乘积，包括 \(k_p\)。

## 3　四轴合并与两片单轴

按 [PF19、22–23](../physical-force163/README.md) 对低带 \(u\)，根的六张面合价超过 \(24/5\)，或距某张 \(c_p\le-99/100\) 面在固定格步内，这两种根的平方质量均为 \(o(m)\)。固定正窗满足所需的低带上端，阈值不随格变。先对 EX34 取四轴和。每边当时间边一次，当空间边三次，后者括号内的面价逐面恰取一次。因此
\[
 \sum_\nu D_\nu
   \le 3g+(3+6t+3/(20t))(m-g)+o(m)
   \le 3m+{3\sqrt{10}\over5}(m-g)+o(m), \tag{EX35}
\]
末步取 \(t=1/\sqrt{40}\)。不使用 PF19 时，六面合价粗界十二也会给 \(3m+3(m-g)+o(m)\)。

取 EX2 的四组相位，但 \(x_e\) 改用中点。归一尺度为 \(\delta^2=4\sin^2(\pi/L)\)，每个混合对实际系数为 \(1/(4\cos^2(\pi/(2L)))=1/4+O(L^{-2})\)，因此 EX2 右端可取 \(4b m/Z_*+\delta^2(\sum_\nu D_\nu+O(L^{-2})m)\)。最短半格环距仍满足原弦下界。这得到中点的 \(u\) 版 EX31。乘 \(\chi\) 时主项不增，导数同 EX3 后的估计。最后用中点距与起点距的差至多一和开根三角不等式，误差由 EX33 给 \(o(\sqrt m)\)。这一步要求截后的配置导数小，未对原正窗梯度直接使用。

只取时间轴 \(\nu=0\)，在 EX34 余下的两个面价和用 \(2(199/100)\) 及 PF22–23。取 \(6t=1+(199/100)/(16t)\)，记 \(\rho_*=(1+\sqrt{797/200})/2<3/2\)。令 \(g_0=\langle u_{\rm time},\chi u_{\rm time}\rangle\)，\(\Xi=\max\{4\|u_{\rm time}\|^2/(27\beta),\mu_L{\cal M}_0(w)/2\}\)。由 EX6、6a，
\[
 \boxed{\quad
 X\|Q_{\mathcal S}f_z\|^2
    \left[\rho_*(m-g)+g-g_0+{b\,\overline{\varphi^2}\over X J_L}m
                            -\Xi+o(m)\right]\ \ge\ J_L m^2 .
 \quad} \tag{EX36}
\]
因此若整个 \(u\) 都在活跃区且几乎沿时间方向，(56) 在 \(m\) 有正下端时必定失败。更一般地，若 \(X\|Q_\mathcal S f_z\|^2\le C\)，则 \(\rho_*(m-g)+g-g_0-\Xi\ge(7/(192C))m^2-o(m)\)。它要求正窗、可见性、梯度取向和 Hessian 矩同时付账。尚未推导出所有正窗均违反此式。

**不用全活跃也能迫出空间分量。** 直接在最初 \(D_\nu(p)\) 的四个混合对用 \(\|M\|\le1\)，得 \(D_\nu(p)\le S_p/2+\sqrt{S_pT_p}/2\)。仅对 \(1-\lambda_p\) 部分这么做，用一次 Cauchy 合并各面，各空间边两次、时间边六次。记 \(m_s=\|u_{\rm space}\|^2,\ m_0=\|u_{\rm time}\|^2,\ g_s=g-g_0\)。则 EX36 内的 \(\rho_*(m-g)+g-g_0\) 还可与下式取小
\[
       m_s+\sqrt{3(m_s-g_s)(m_0-g_0)} .
 \tag{EX37}
\]
令 \(x=m_s/m\)，由 \(x+\sqrt{3x(1-x)}\le2\sqrt x\) 得
\[
 \inf_{|z|=1}\|u_{z,\rm space}\|^2
 \ \ge\ \left({7\over384C}\right)^2\!
           \left(\inf_{|z|=1}\|u_z\|^2\right)^3-o(1)
 \tag{EX38}
\]
在 (56) 误差统一 \(\le C/X\) 且 \(\inf m>0\) 的共同子空间上成立。最后一式用 \(\Xi\ge0\)，根号估计来自 \(\sqrt x+\sqrt{3(1-x)}\le2\)。从而正失配支在同一批 \(\Omega(X)\) 维方向上具有一致正的**原空间边**梯度 Gram 下端。仅从总活跃质量 \(g\) 不能把这个下端转给 \(g_s\)。

## 4　六张面同时选系数

EX32 第一步配方对所有 \(t>0\) 成立。若 \(16t<c\)，第二步改为用 \(R\le S_p/2\)。合起来
\[
 D_\nu(p)\le t T_p+
 \max\left\{\tfrac12+{1-c\over32t},-\tfrac12+{1+c\over32t}\right\} S_p .
\]
令空间边系数等于 \(5/8\)，所需最小 \(t\) 为
\[
              t(c)=\tfrac14\max\{1-c,(1+c)/9\}. \tag{EX39}
\]
它可按每张面单独选择。以下核对在一根时间边上六个这样的系数之和至多 \(5/4\)，低谱例外只贡献 \(o(m)\)。

记 \(q=45/19\)，
\[
 F(c)=c-{1+c^2\over2(q+c)}
     ={q+c\over2}-{1+q^2\over2(q+c)} .
\]
在 [PF18](../physical-force163/README.md) 考虑任意二维色平面，两条正交单位方向给出的右端之和至多 \(2\sum_i F(c_i)\)。由极小极大，若 \(\sum_{i=1}^6 F(c_i)\le-1/100\)，则中心三维速度中有一个二维平面使 PF18 右端对单位向量均 \(\le-1/100\)。因延拓后速度平方至多三，十九根边主块的第二个最低根 \(\le-1/300\)。故 [PF13、PF23](../physical-force163/README.md) 给这些中心边的总平方质量 \(o(m)\)。这里先用了 PF18，再作六面比较，尚未将所有 \(c_i\) 换成均值。

对 \(-1\le c\le1\) 有统一的有理数上界
\[
 4t(c)\le {5\over6}-{6\over7}F(c)-{1\over192}. \tag{EX40}
\]
对于第一支，
\[
 2(q+c)\left(c-\tfrac16-\tfrac67 F(c)\right)
    ={456c^2+137c+27\over399}
    ={(912c+137)^2+30479\over1824\cdot399}.
\]
右端的下界严格大于 \(2(q+1)/192\)。第二支由 \(F(c)\) 单增只需查 \(c=1\)，该处 \(5/6-6F(1)/7-2/9=17/2016>1/192\)。所以在其余根上
\[
           \sum_i t(c_i)\le {5\over4}+{3\over1400}-{1\over128}
                         < 5/4 . \tag{EX41}
\]

仅在 \(1-\lambda_p\) 部分应用 EX39。每空间边两张时间面，给 \(2\cdot5/8=5/4\)。每时间边六张面，用 EX41。由于 \(t(c)\le1/2\)，把面权换成边权的误差仍是 \(o(m)\)。EX36、37 遂合成
\[
 \boxed{\quad
 X\|Q_{\mathcal S}f_z\|^2\!
 \left[\min\left\{\tfrac54(m-g)+g_s,\
             m_s+\sqrt{3(m_s-g_s)(m_0-g_0)}\right\}
      -\Xi+o(m)\right]\ge J_Lm^2 .
 \quad} \tag{EX42}
\]
此处 \(b\) 固定且 \(X\to\infty\)，EX36 中的 \(O(b/X)m\) 已计入误差。因 \(g_s\le g\)，联立全谱梯度项后得到
\(X\mathfrak q_{\rm vis}(f_z)\ge(1+7/240-o(1))m\)。
保持了原 Wilson 六钉和真实两片的所有方向，未要求片号转轴不变。

## 5　直接对真实错号率的全谱估计

用 [EX6b](SLICE.md) 的等方差时间边表，保留 \(V_\varphi,d,\Delta\) 的原义。存在固定 \(c,C>0\)，置
\[
    A_L=V_\varphi+Cd,\qquad
    B_L=(5/4+C e^{-c\sqrt\beta})d+6\Delta .
\]
对每个平移和点规不变标量 \(f\)，无须先选窗，均有
\[
 \boxed{\quad
 \|Q_{\mathcal S} f\|^2
     \ge J_L^2 \left\langle f,{H_0\over A_L H_0+B_L}f\right\rangle .
 \quad}\tag{EX43}
\]
取 \(v=\mathcal D g\)，先截有限谱。EX39、41 现在应用于整个时间面，未使用 \(\chi\)。记 \(P_{\rm bad}\) 为 EX41 所剔除的时间边投影。因 \(t(c)\le1/2\)，原 \(D_0\) 之和至多 \(5\|v\|^2/4+3\|P_{\rm bad}v\|^2\)。此处 \(v\) 未必在低带。按 PF13 对 \(H_1\le\tau\) 取充分小固定 \(\tau>0\)，带外按谱定理，
\[
 \|P_{\rm bad}v\|^2
 \le C e^{-c\sqrt\beta}\|v\|^2+(2/\tau)\|H_0g\|^2.
\]
在 EX1 中整项乘 \(d\)。等方差修正给混合对增加 \(\Delta\)，按有界面度至多 \(6\Delta\|v\|^2\)。其余步骤与 EX6b 相同，用 \(g=(A_LH_0+B_L)^{-1}f\) 即得 EX43。特别地，带外误差只加到 \(A_L\)，没有要求未知的带外小量去支付 \(L^2\)。

取 \(x=Z_*H_0\)。乘 \(X\) 后，EX43 右边的符号满足
\[
 {J_L^2 x\over A_L x/X+L^2 B_L}
 \ \ge\ {J_L^2\over A_L/X+L^2 B_L}(1-e^{-x}),
\]
因为 \(1-e^{-x}\le\min(x,1)\) 且左端单增。对 (55) 的 \(f_{e_j}\) 用原概率加权。[ST1、ST2](../physical-stride168/WINDOW.md) 表明，\(1-e^{-x}\) 的原号读数为 \(p_*\)，去掉非不变部分及 \(x>X\) 至多损 \(C/X\)。两项是正交谱投影损失，无须再开根。得到
\[
 \boxed{\quad
 X\sum_j p_j\|(1-\Pi_{\mathcal S})f_{e_j}\|^2
       \ \ge\ (7/240-o(1))\, [p_*-C/X]_+ .
 \quad}\tag{EX44}
\]
左边也可用所有平移片对的平均。故片误差均值若改善为 \(o(1/X)\)，便迫使 \(p_*\to0\)。现有 (55) 只给 \(O(1/X)\)，不能直接触发这个条件。EX44 的左边不含任何梯度费用，右边不含人为预定的窗端。
