# 第 168 轮三路共用的输入与核验口径

2026-12-17。分析侧提供第 26、30、32、34–36 手的对话稿，本页按原编号整理数学定义。给定的估计先作条件输入，正文另行证明的步骤以各自编号为准。没有将未归档的分析稿当作 Lean 证明。

## 几何和双副本

普通 S1 无界支，同一原提取，\(X=K_n(1)^2/K_n(2)\) 在空间 \(u(4,8,32)\) 读取。工作圆四边 \(L a_{\rm lat}=16u\)，\(Z_*=XL^2\)，\(8\mid L\)。基本 \(SU(2)\)，球度量、正边概率 Haar、速度 \(v_eU_e\)，
\[
 S=\sum_p (1-\operatorname{Re}P_p),\quad \rho=e^{-\beta S}/Z,\quad
 {\cal D}=\beta^{-1/2}d,\quad H_0={\cal D}^*_\rho{\cal D},\quad
 H_1=(\nabla_\rho^*\nabla+2)/\beta+\operatorname{Hess}S,\quad
 H_1{\cal D}={\cal D}H_0 .
\]
每张正向面一次，实部为半迹。见 [WF](../physical-forms162/README.md)、[CF](../physical-clock160/README.md)、[SU](../physical-screen165/README.md)，辅助扩散时间与热时间分别记账。

按 [SC2–5、23–26](../physical-scales159/README.md) 的四色表，\(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\) 为角向扫描。两份独立同参原场，\(P_{\diamond,e}\) 给定除两根同名边外全部场以及 \(s_e(U)\cdot U_e+s_e(U')\cdot U'_e\) 后重抽这两根。\(s_e\) 是六钉。对一整色 \(C\)
\[
 P_{\diamond,C}=\prod_{e\in C}P_{\diamond,e},\qquad
 K_{\diamond,C}=(K\otimes K)P_{\diamond,C}(K\otimes K).
 \tag{29}
\]
同色不共面，各对投影对易。逐对保和，\(P_e\otimes P_e\preceq P_{\diamond,e}\) 中 \(P_e\) 为全边条件热浴。\(A\) 为真片硬号，\(p_j=\Pr(A=j),\ a_j=\mathbf1_{\{A=j\}}/\sqrt{p_j}\)，
\(b_{jk}=(a_j\otimes a_k-a_k\otimes a_j)/\sqrt2\)。
\[
 \Gamma_m=\binom M2^{-1}\sum_{j<k}\langle b_{jk},K_{\diamond,C}^m b_{jk}\rangle .
\]
需从原号留存扣换号留存。

## 硬号及可见性

\(\mathcal S=(-L/8,L/8)\) 和 \(\mathcal S'=(3L/8,5L/8)\) 各取两张完整空间片，\(\Pi_{\mathcal S}\) 为条件期望。试验标量点规不变、全格平移不变，均值零，方差一。记录
\[
 {\mathfrak q}_{\rm vis}(f)=L^2\|{\cal D} f\|_2^2+
                 \|(I-\Pi_{\mathcal S})f\|_2^2 .
\]
多维结论要求共同 Gram。\(6^4\) 必须改片位，仅 \(8^4\) 可在两档中保留原比例。小格上另披露 \(\chi\) 及窗口替代。

令 \(\mathsf A z=\sum_j z_j a_j\)，\(M=X+O(1)\)，\(3/(4M)\le p_j\le5/(4M)\)。两对片的号表 \(\mathsf A,\mathsf A'\) 由半周期平移相连。SU21、29 的同批原平滑表 \(F\) 缺列补零，满足
\(\|F-\mathsf A\|_{\rm HS}^2=O(1),\ \|\mathcal DF\|_{\rm HS}^2\le C/L^2\)。
\[
 M^{-1}\|\mathbf1_{[\Lambda,\infty)}(H_0)\mathsf A\|_{\rm HS}^2
 \le C/X+C\beta^{3/2}/(XL^2), \qquad \Lambda=c\beta^{-3/2}. \tag{54}
\]
\(\Pi_{\mathscr G}\) 对点规与全格平移取平均，\(\Pi_{\mathscr G}\mathsf A=\Pi_{\mathscr G}\mathsf A'\)。置 \(f_z=\mathbf1_{[0,X]}(Z_*H_0)\Pi_{\mathscr G}\mathsf A z\)，
\[
 \sum_j(\|f_{e_j}-\mathsf A e_j\|^2+\|f_{e_j}-\mathsf A'e_j\|^2+
                   L^2\|{\cal D}f_{e_j}\|^2)\le C. \tag{55}
\]
删除任意预定小比例的方向，在共同系数空间上
\[
 {\mathfrak q}_{\rm vis}(f_z)\le C'/X\quad(|z|=1). \tag{56}
\]
这里二次型也可评估未归一化的像。

## 正窗与距离矩

固定 \(0<a<b<\infty\)，令
\[
 u_z=\sqrt{Z_*}{\cal D}\mathbf1_{[a,b]}(Z_*H_0)f_z,\quad
 w_z=\chi u_z,\quad r_z=(Z_*H_1)^{-1}u_z,\quad
      \chi_e=1-\bar W(e,U).
\]
逆只取正窗，乘子保留 SU9–15、SU20a 的共同档、双套锚和全平移平均。
\[
 Z_*\mathfrak h(r_z,w_z)=\langle u_z,\chi u_z\rangle . \tag{57}
\]
按有向面原顺序将扰动平行搬到面基点，记
\(C_p(v)=\sum v_i'\)，\(J_p(v)=\sum_{i<j}[v_i',v_j']\)，
\([v,w]=2v\times w\)，\(J_p(r,w)=(J_p(r+w)-J_p(r)-J_p(w))/2\)。
需同时记录
\[
 \begin{aligned}
 A_{1a}&=\langle\nabla r,\chi\nabla u\rangle,\qquad
 A_{1b}=\langle\nabla r,(\nabla\chi)\otimes u\rangle,\qquad
 A_2=2\langle r,w\rangle,\\
 A_3&=\beta E_\rho\sum_p\operatorname{Re}P_p\,C_p(r)\cdot C_p(w),\qquad
 A_4=\beta E_\rho\sum_p\operatorname{Im}P_p\cdot J_p(r,w),\\
 A_{1a}+A_{1b}+A_2+A_3+A_4&={\beta\over XL^2}\langle u,\chi u\rangle .
 \end{aligned}\tag{58}
\]
不得去掉 \(A_{1b}\)，不得将混合项逐项假定非负。取正边起点的最短环面欧氏距离，第 36 手给出待核输入
\[
 \beta^{-1} E_\rho\sum_{e,g}\operatorname{dist}_2(x_e,x_g)^2
             |\nabla_g w_e|^2\le (9\pi^2/2+o(1))\|u\|^2 . \tag{59}
\]
称 WF24 与 SU20a 乘子导数分别给主项与 \(O(\beta^{-1/24}\log^2\beta)\|u\|^2\) 新增项。导数尾自身不推出局部可测性。

置 \(p_*=\Pr_\rho(A(U_0)\ne A(U_{Z_*}))\)，\({\cal U}z=u_z,\ G_{a,b}={\cal U}^*\chi {\cal U}\)。第 36 手二分所用读数为
\[
 c[4p_*/5-a-C/b-o(1)]_+^2
 \le {\operatorname{tr}G_{a,b}\over M}
 \le {4b\over3(1-e^{-b})}p_* . \tag{60}
\]
正失配支要求同批 \(\Omega(X)\) 维上保留两片可见性、正窗梯度及截断质量。若每个固定窗的归一化迹皆趋零，则 \(p_*\to0\)，极慢支要求 \(X-o(X)\) 维原号集中于 \(\lambda=o(1/(XL^2))\)。没有输入真实反向下界。
