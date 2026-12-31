# 从亏损反推同一只普通圆上的费用

沿 [SI1–7](Layers.md) 和 [SI8–13](Geometry.md)。取 \(d=2,3,\ N=M^d\)，所有空间网原点和缺口位置等权平均。第二向可用原型 \(S^{(2)}\) 或短矩形，第三向可用 \(S^{(3)}\) 或短边带。令 \(\mathcal R\) 为相应的同样本费用，\(\mathscr R_\mu=E_\mu\mathcal R\)。每项都在未筛选条件下真重抽。二向原型 \(k_y=4,r_y=d_y=1/(4M)\) 时 \(\mathscr R_\mu=M^2s_2/L^2\)。三向取 \(k_y=k_z=4\)、第二向原型及第三向贴壁时
\[
 \mathscr R_\mu=(M^2 s_2(r_y)+M^3 e_{3,\delta})/L^2,\quad
 0<r_y\le d_y,\quad 4d_y<\delta .
\]
此处 \(s_2(r_y)\) 保持第 290 轮柱宽 \(1/M\)，只改两邻墙间距。其它 \(k_z\) 记为 \(e_{3,\delta}(d_z)\)。下文 \(\kappa=(1-1/k_y)(1-{\bf1}_{d=3}/k_z)>0\)。

## 1　单次三截面与逐样本反查

取 \(D_v=O_v\)，不作额外补报或压缩。用 \(S_{\rm t}(j,v)\) 表给整圈柱壁后，柱内时刻 \(ja\) 的私截面与 \(ja+3/32\)、\(ja\pm ra\) 一端或两端的私截面作真交换，上截 \(L\)。计算 \(\bar S_{\rm t}\) 时同时平均时位、空间原点和格室。由单面分解，给 \(O_v\) 后完整两组原片的信息密度就是给柱壁后两组私截面的信息密度。因为完整片的柱外部分是已知条件，私片给柱壁后与柱外其余场独立。此句只在 \(\mu\) 用。重抽从信息密度到交换分数，每次期望的正亏损至多三。

令
\[
 \mathcal Y=\left[\frac1{nL}\sum_j [i_\mu(x_{ja}^{\circ}:x_{ja+3/32}^{\circ})]_0^L
              -L^{-1}[i_\mu(x_0^\circ:x_{T/2}^\circ)]_0^L\right]_+ ,
\]
圆圈表示全片的四、六步环，使用 [TR3–5](../physical-relay290/Traverse.md) 和 [CC1](../physical-relay290/Triple.md) 的规轨道输入。也可全用完整原片。则
\[
 \boxed{\quad
 E_\mu\left[\kappa F_\varphi\mathcal Y
       - B_\varphi(\kappa\mathcal Y,\mathcal R)
       -N\bar S_{\rm t}/L\right]_+=o(1).
 \quad}                                                           \tag{SI14}
\]
确实，在 \(P\) 下先以 \(V_L\) 替 \(\mathcal Y\)。将 SI13 的
\(\rho=1-\kappa/N,\ Q_0=\mathcal R/N\) 代入 SI4 的截断版和 SI6 的 \(C=\infty\) 式。原分数时均为 \(F_\varphi V_L+o_{L^1}(1)\)。对 \(B\) 用一阶齐次性，乘 \(N\) 即得。再按 [TR4–5](../physical-relay290/Traverse.md) 和 IQ48，\(\mathcal Y\) 在空号支距 \(V_L\) 一范 \(o(1)\)，在非空支一范 \(o(1)\)。\(B_\varphi\) 对首参的 Lipschitz 常数为 \(F_\varphi\)。在非空支对正部只用后两项非负，即得未筛选式。该式可以乘任意事后事件指示。若只给固定有限的 \(k_x\) 套原点，则换 \(\kappa\) 为 \((1-1/k_x)\kappa\)。

沿 \(\mathcal H/L\to v\)，写 \(s_{\rm t}=E_\mu\bar S_{\rm t}\)。由 SI14、凹性和 \(E_\mu\mathcal Y\to v/2\)，
\[
 \frac{2N s_{\rm t}}L\ge \kappa v F_\varphi-
                     B_\varphi(\kappa v,2\mathscr R_\mu)-o(1).     \tag{SI15}
\]
若 \(s_{\rm t}=o(L)\)，则按 SI7 同一阈值论证，
\[
 E_\mu[\kappa e^{-h}\mathcal Y-\mathcal R]_+=o(1),\qquad
 \liminf \mathscr R_\mu\ge\tfrac12\kappa v e^{-h}.                 \tag{SI16}
\]
固定间距约定 \(h=0\)。若只取一向宽 \(w_0\) 的条带，则 SI14 的 \(N=1,\ \kappa=w_0,\ \mathcal R=0\)，与 TR1 的双向式一致。

**读数不为零时。** 单向取 \(x=\kappa v e^{-h}>0\)，若
\(\limsup 2Ns_{\rm t}/L\le\eta x,\ 0\le\eta<1\)，则
\[
 \liminf 2\mathscr R_\mu\ge x t,\qquad
 t(1-\log t)=1-\eta,\quad 0<t\le1.
\]
这是有截断非线性的交线费用，来自对每一层实得段长都使用同一个费用。没有待选的稀疏中心间距因子。若允许柱外再补报 \(q_0L^2\) 个自然对数单位，应该测给完整摘要后的条件分数，此时将 \(\mathcal R\) 改成 \(\mathcal R+Nq_0\)。只给旧柱壁的重抽不会自动包含补报。

## 2　给号单片和原中片的测试

取 [SR15–16](../physical-relay290/Grid.md) 的给号单片先验 \(p_i/\theta\)，\(v_k\) 表同一号下独立 \(k\) 张缺口片的互信息，零质量取零。有
\[
 \boxed{\quad \theta v_1/L\ \le\ 2\mathscr R_\mu/\kappa+o(1).\quad} \tag{SI17}
\]
先固定 \(k_x\)，选色时加入全部所需有限空间平移。对任意固定 \(k\)，用 \(l=4(k+1)\) 的真实起段字 \(J\) 给出独立的模拟缺口片记录 \(W\)。星位空。给整场后 \(W\) 的生成核仅经 \(J\)，用 [SR27](../physical-relay290/Clock.md) 即得 \(E_P(\Gamma-b)_+=o(b)\)，无需另截模拟输出。按 SR16 及其后两式，
\[
 I_P(W:\mathcal X)\le\theta L v_k+o_k(b),\qquad
 I_P(W:O_u)\ge\theta L(2v_k-v_{2k})-o_k(b).
\]
第二式在模板位置由真实缺口片和星位可读。因为 \(J\) 在目标位置的有限空间平移下不变，生成核始终只用模板位置的通道，故适用于每个所需错位。若模拟记录连续，先对它有限分箱使用 SI13，再取上确界，有限项可用共同细分逼近。这里 SI9 误差不依赖分箱数。以 \(a_k=\theta v_k/L\)，再用 \(E_P\mathcal R\le(2+o(1))\mathscr R_\mu\) 得
\[
 a_{2k}\ge(1+\kappa_x/N)a_k-2\mathscr R_\mu/N-o_k(1).
\]
固定次倍增后用 \(0\le a_k\le1+o(1)\)，再送次数趋无穷，给出 SI17 的 \(\kappa_x\) 版本。对于 \(k=1\)，按 [CY21](../physical-cylinder296/Delay.md) 可用 \(4(s(g_0,0)-s(g_1,0))/L\) 代替 \(\theta v_1/L\)，这里按同页非对称两片读法，\(k=1,l=8\) 只用 SR7–10、SR27。两时距 \(g_0,g_1\ge4\) 满足 \(cag_0\to0,\ cag_1\to\log2\)。该实测量与 \(k_x\) 及重选的色表无关。故可送 \(k_x\to\infty\)，再换回任一满足 CY21 的表。若不换表也不用 CY21，则保留选定的 \(\kappa_x\)。

取 [SR1–3](../physical-relay290/Clockwork.md) 的未筛选短桥 \(R,S\) 和单片共同质量 \(\omega\)，按 [SR22–24](../physical-relay290/Readout.md) 对两小区各用 SI17 一次，得到
\[
 \boxed{\quad E_\mu\min\{1,(R+S)/L\}
             +4\mathscr R_\mu/\kappa
       \ \ge\ (1+\omega)/2-o(1).\quad}                              \tag{SI18}
\]
同样替换 SR3 右端系数。两小区各需放得下所选格室及固定正余量。三向式仅需第二向较短间距和第三向贴壁或边带试验，不再单列旧墙交会增量。二向用原布局 \(k_y=4\) 时，\(M^2 s_2/L^2\) 前的系数从 SR1 的 \(144\) 降为 \(16/3\)。三向的共同系数为 \(64/9\)。两项改进都不要求 \(v>0\)。

## 3　同一处真实 Wilson 开核

第二向取短矩形，菜单在所有位置同形。以 \(\mathscr R_{3,\mu}=E_\mu\mathcal R_3\) 表第三向所选费用，取
\[
 B_*=\max\left\{
  \frac{\kappa e^{-h} v}{2}\ {\bf1}_{\{s_{\rm t}=o(L)\}},
  \ \frac{\kappa}{4}\liminf\big((1+\omega)/2-E_\mu\min\{1,(R+S)/L\}\big)_+
 \right\}.
\]
第一项只在整条所取子列满足其条件时使用，第二项只在存在 SR1 布局时使用。由 SI16、SI18 及空间平移反射，
\[
 \liminf E_\mu\min_\ell S^{\rm rect}_\ell/b
   \ \ge\ d_*:=\frac{(B_*-\limsup\mathscr R_{3,\mu})_+}{2M^2}.      \tag{SI19}
\]
因此在预定交线一处，任意 \(0<\eta<d_*\)，该有限菜单所有矩形同时过 \(\eta b\) 的概率下极限至少 \((d_*-\eta)/(1-\eta)\)。此处对各处重抽采用相同的平移反射协变耦合，例如各项给首样本后独立。

若 \(d_*>0\)，对每一只矩形用 [CF11、CF20](../physical-collar299/Transfer.md) 及 [CF17](../physical-collar299/Force.md)。令 \(R_*=\lfloor e^{\zeta b}\rfloor,\ 0<2\zeta<d_*\)，则
\[
 \begin{split}
 \liminf E_{Z_{\rm rect}}\min_{I\subset +} e_I(R_*,Z_{\rm rect})
     &\ge d_*/2-\zeta,\\
 \liminf E_{Z_{\rm rect}}\min\{1,\mathcal E(Z_{\rm rect})/
                       \Lambda_{R_*}(Z_{\rm rect})\}
     &\ge(d_*-\alpha)/(1-\alpha),\qquad \zeta<\alpha<d_* .
 \end{split}                                                       \tag{SI20}
\]
\(e_I\) 是正臂上任意正长整步子段在真实端点加权下的最佳有符号相对平方误差。第一式用 CF11 取 \(t=\sqrt b\) 和同阶尾参数，正负臂反射对称，再用 CF20。第二式用 CF17 取 \(u=\alpha b\)，\(\mathcal E\) 是中央截面的两侧朝内电面力后验差的平方和按 [CF15](../physical-collar299/Force.md) 给短壁后求真条件期望再乘 \(\beta^2/4\)，\(\Lambda\) 是给短侧壁的辅助加权拉普拉斯根。两式都没有用整墙条件替换短壁条件。

这里可直接检验 SI15、SI18 与 SI20 的反向上端。现有同史普通转移热表只在无交叉条件的分离带时给所用上端。没有推出 SI20 左端小，也没有将任何条件核或辅助根的大小解释成物理质量。
