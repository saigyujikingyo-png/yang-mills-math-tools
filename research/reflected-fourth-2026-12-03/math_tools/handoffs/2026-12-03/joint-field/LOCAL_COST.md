# 扩词时控制全片桥的得分成本

设 \(X_t\) 是普通 Wilson 真空的完整空间片，\(f=f(X_0)\in L^2\)。桥的端点为 \(X_{-m},X_m\)，\(m\ge1\)。写
\[
\mathcal V_{ma}(f)=E\operatorname{Var}(f\mid X_{-m},X_m).
\]
在这条带中，端点空间边固定，其余空间边以及连接各片的时间边可动。下文的条件积分均用原作用。每条可动边 \(e\) 在给定其他边后是单位三球上的倾斜 Haar 律
\[
d\mu_{h_e}(u)\propto e^{h_e\cdot u}du,\qquad
L_e=-\Delta_e-\nabla_e(h_e\cdot u_e)\cdot\nabla_e .
\]
普通空间边的 \(|h_e|\le H_*=4\beta_s+2\beta_t\)。若包含时间边，统一取 \(H_*=\max(4\beta_s+2\beta_t,6\beta_t)\)。以下结论要求每个基本面上的边互异，两档各向同性盒均满足。

## 适用于同色多边词的界

把选中的可动边分为 \(k\) 色，同色两边不共基本面。在偶周期盒可用方向和横向坐标和的奇偶着色。中央片的同一方向只需两色，全部空间方向可用六色，整带含时间边可用八色。对每条选中边 \(e\) 取试函数 \(\phi_e\)。固定其所属颜色之外的变量后，要求它在**本色所有链接上的总次数**至多 \(D\)，\(D\ge1\)。允许同色交叉项，外部系数只需满足所用的平方可积性。定义
\[
S=\sum_eL_e\phi_e,\quad
\mathcal E=\sum_e E|\nabla_e\phi_e|^2,\quad
C_D=k[D(D+2)+(2D+1)H_*].
\]
则有
\[
\boxed{\quad G=E S^2\le C_D\mathcal E,\qquad
\mathcal V_{ma}(f)\ge \frac{|E fS|^2}{C_D\mathcal E}.\quad} \tag{1}
\]
分母为零时取零。每个 \(L_e\phi_e\) 给定其余边条件均值为零，故与任意端点函数正交。第二式由第一式及 Cauchy–Schwarz 得到。若 \(f\) 光滑，响应仅由中央空间边贡献，等于 \(\sum_{e\ {\rm 中央}} E\nabla_e f\cdot\nabla_e\phi_e\)。实测时也可直接用 \(G\) 替换 \(C_D\mathcal E\)。同一响应的这两个下界取优一次。

这里受控的是每单位梯度的成本。它只随所用色数、次数和耦合变化。若一个空间环在同色上经过两条边，就必须把这两次都计入 \(D\)。该界没有对真实传播态的响应作假设。

### 单边次数估计

取 \(h=H\hat h,\ t=\hat h\cdot u\)。\(H=0\) 时方向任选。在垂直于 \(\hat h\) 的三维空间按实齐次调和多项式 \(Y_\ell\) 分解。每个扇区的函数是 \(Y_\ell(u_\perp)P(t)\)。这是把垂直变量的齐次多项式依次减去半径平方乘低次多项式，再用 \(|u_\perp|^2=1-t^2\) 的结果。次数上限 \(D\) 给 \(\deg P\le D-\ell\)。内积的径向权为 \(e^{Ht}(1-t^2)^{\ell+1/2}\)。作用在 \(P\) 上的算子为
\[
-(1-t^2)P''+(2\ell+3)tP'+\ell(\ell+2)P
+H[-(1-t^2)P'+\ell t P].
\]
这里用了 \(\nabla t\cdot\nabla Y_\ell=-\ell tY_\ell\) 及球面特征值 \(\ell(\ell+2)\)。

取该权下首项正的标准正交多项式 \(P_j=\kappa_j(t^j+a_jt^{j-1}+\cdots)\)，\(a_0=0\)。乘 \(t\) 的矩阵 \(X\) 为对称三对角收缩，上副对角为正，记 \(b_j=X_{jj}\)。对比首两项得 \(a_{j+1}=a_j-b_j\)。因 \(L\) 自伴且最多升一次，其矩阵也为三对角。令 \(n_j=\ell+j\)，逐项比较得
\[
 L_{j,j+1}=H n_j X_{j,j+1},\qquad
 L_{jj}=n_j(n_j+2)+H\left(n_j b_j+\sum_{i<j} b_i\right).
\]
末阶仍使用未截断递推得到的 \(b_j\)。[正交多项式三项递推](https://dlmf.nist.gov/18.2#iv)

对任意有限系数向量 \(x\)，令 \(y_j=\sqrt{n_j}|x_j|\)。因 \(n_j\le\sqrt{n_j n_{j+1}}\) 且 \(X_{j,j+1}\ge0\)，带 \(b_j n_j\) 的对角项和全部邻项之和除以 \(H\) 后至多为 \(y^\top Xy\le\sum n_j|x_j|^2\)。剩余和 \(\sum_{i<j}b_i\le j\le n_j\)。这就证明了保留每个次数的二次型界
\[
 \langle p,Lp\rangle\le\sum_j[n_j(n_j+2)+2Hn_j]|x_j|^2 .
\]
零场时直接取对角矩阵。固定一色外部，这一色的条件律是乘积。用各边上述正交基的张量积，次数至多 \(D\) 的多项式仅含 \(\sum n_e\le D\) 的项。沿每个坐标应用上界并相加，得到
\[
 \sum_{e\in c}E_c|\nabla_e p|^2
 \le [D(D+2)+2DH_*] E_c p^2. \tag{2}
\]
此处 \(E_c\) 是只积分该色。保留 \(n_e=0\) 时系数为零，消除了对全部空闲链接的计费。

### 从梯度到得分，保留同色混合项

令 \(D_i\) 为单边上的单位四元数生成元，\(D_i u=e_i u\)，\(V=h\cdot u\)。其流是等距变换，故与球面 Laplacian 交换，且 \([D_i,L]p=-\nabla(D_iV)\cdot\nabla p\)。用 \(D_jD_iV=h\cdot e_i e_j u\) 的对称部分 \(-\delta_{ij} V\) 及分部积分，得
\[
 E_c(L_e\phi_e)^2
 =\sum_i E_c|\nabla_e D_{ei}\phi_e|^2+
 E_c[(h_e\cdot u_e)|\nabla_e\phi_e|^2].
\]
不同同色边的算子交换。分部积分两次给
\[
 E_c[(L_e\phi_e)(L_b\phi_b)]
 =\sum_{i,j}E_c[(D_{ei}D_{bj}\phi_e)(D_{ei}D_{bj}\phi_b)]\quad(e\ne b).
\]
用 \(2ab\le a^2+b^2\) 对每个无序对取界，连同对角项得到
\[
 E_c\Big(\sum_{e\in c}L_e\phi_e\Big)^2
 \le \sum_{e\in c,i}\sum_{b\in c}E_c|\nabla_b D_{ei}\phi_e|^2
       +H_*\sum_{e\in c}E_c|\nabla_e\phi_e|^2 .
\]
\(D_{ei}\) 保持多项式次数，故可对每项用式 (2)。再对 \(k\) 色之和用 Cauchy–Schwarz 即证式 (1)。这也容许不同边使用不同势。

### 本次三词的具体常数

取共同方向上全部空间边，\(p=u\cdot g,\ z=u\cdot b\)，其中 \(g\) 为两正两负四钉之和，\(b\) 是四钉平均。取 \(\phi_e=p\sum_j c_jT_j(z)/\sqrt{V_{\rm box}}\)。每个空间钉的另一条平行边颜色相反，故 \(D=1+\max\{j:c_j\ne0\}\)。对 \(j=0,1,2\)，两色系数 \(C_3=30+84\beta\)，在两档分别为 \(223.131792\)、\(240.870492\)。又因 \(|g|\le4,\ |b|\le1,\ |T_j'|\le j^2\)，有
\[
\mathcal E\le16\left[\sum_j(1+j^2)|c_j|\right]^2 .
\]
实际三词的联合验收用带符号的原成本。以上粗上界可在新词尚无成本样本时使用。

## 向两侧各走一步，严格降低同一响应的成本

现设 \(m\ge2\)，原 \(S\) 仅使用中央空间边，且各 \(\phi_e\) 只依赖中央空间片。选中边在前后各一片的对应空间边组成 \(B\)，令 \(L_B=\sum_{b\in B}L_b\)。两片可共用 \(k\) 色。取
\[
\widehat S=S-C_1^{-1}L_B S,\quad C_1=k(3+3H_*).
\]
新增项在固定中央片后均值为零，也与端点正交，故 \(E f\widehat S=E fS\)。在 \(B\) 的每个颜色上，\(S\) 是常数和各条边一次项之和。式 (1) 给
\[
 E\widehat S^2\le G-\frac1{C_1}\sum_{b\in B}E|\nabla_b S|^2 .
\]
每个 \(b\) 只出现在配对的一个时间钉中。固定其余边后，对应线性系数的长度为 \(\beta_t|\nabla_e\phi_e|\)，因为乘单位四元数与取逆都是正交变换。对单位方向 \(w\)，倾斜 Haar 律有
\[
 E_h[1-(u\cdot w)^2]\ge\frac{3}{4+H}.
\]
确实，轴向 \(t^2\) 的均值至少为 Haar 值 \(1/4\)，因为在 \(|t|\) 上乘以递增的 \(\cosh(Ht)\)。三个横向二矩相等，故轴向二矩最大。对 \(t^2/2\) 用分部积分得 \(3E_h t^2=E_h[(1+Ht)(1-t^2)]\le(1+H)E_h(1-t^2)\)。两侧相加即得
\[
 \boxed{\quad E\widehat S^2\le G-\frac{6\beta_t^2}{(4+H_*)C_1}\mathcal E
 \ \le (1-\delta)G,\qquad
 \delta=\frac{6\beta_t^2}{(4+H_*)C_1 C_D}.\quad} \tag{3}
\]
只用原 \(R=E f S,G\) 就能得到新的保守线性行 \(2R-(1-\delta)G\)，响应符号与原试词一致。两色三次的两档 \(\delta\) 分别大于 \(0.0000899844\)、\(0.0000854500\)。这是对中央得分成本的相对削减。它适用于任意中央波函数，幅度很小。本轮预先固定的区间仍按原行计算。

### 同时降低单个原响应的抽样方差

对本轮 \(r_1\) 的正反两臂 \(Y^+=F_8-J_4,\ Y^-=-F_{-10}-J_{-4}\)，令
\[
 A=\tfrac12[Y^+(S^0+2S^-)+Y^-(S^0+2S^+)] .
\]
在单个中心、单个方向，\(Y^\pm\) 均避开 \(\pm1\) 两层的空间边。故 \(A\) 在每个邻层色上的总次数至多一。原响应也可用 \(\widehat A=A-C_1^{-1}L_B A\) 读取。其均值相同，且
\[
 \operatorname{Var}\widehat A\le\operatorname{Var} A-
 C_1^{-1}E\left[(Y^+)^2\sum_{b\in B^-}|\nabla_b S|^2+
 (Y^-)^2\sum_{b\in B^+}|\nabla_b S|^2\right] .
\]
用式 (1) 的成本证明作用到 \(A\) 即得。这里是单次平衡原场的单中心方差。不同中心、不同时间和热浴更新间的协方差仍须另测。一格的 \(J_{\pm1}\) 与邻层重叠，需要连同它的导数一起处理。

在式 (3) 的具体实现中，设邻层空间边为 \(v\)，该边在 \(S^\pm\) 中的线性项为 \(\ell\cdot v\)，邻层六钉为 \(H_v\)。直接计算
\[
 L_v(\ell\cdot v)=3\ell\cdot v+
 \beta[(\ell\cdot v)(v\cdot H_v)-\ell\cdot H_v].
\]
函数 shear_bridge_neighbor.evaluate 在原四元数张量上同时给出 \(A,S^2,\widehat A,\widehat S^2,Y^+Y^-\) 的全时间、方向平均。已用两个独立尺寸的固定构型对照旧原行和三生成元求导。其 row 入口直接用已有十六列生成保守成本行。

## 整带扩词的极限与可测范围

固定有限盒及有限带。令 \(\mathcal U\) 是所有带内可动边 \(L_e\phi_e\) 的线性包，\(\phi_e\) 允许依赖带内所有边和两个端片，取任意有限次数实多项式。在这条带的 \(L^2\) 中，
\[
\overline{\mathcal U}=\{g:E[g\mid X_{-m},X_m]=0\},\qquad
\mathcal V_{ma}(f)=\sup_{S\in\mathcal U}(2E fS-E S^2). \tag{4}
\]
证明只需刻画正交补。对每条边，以其余坐标的多项式乘任一单边多项式作试词。多项式在紧致群积上稠密，由可数基得对几乎所有外部条件，正交补中的 \(g\) 满足 \(\int gL_ep\,d\mu_h=0\) 对全部单边多项式成立。写 \(w=e^{h\cdot u},\ z=wg\)，取 \(z\) 的 Haar 球谐截断 \(p_N\)。因 \(-\Delta\) 与截断交换，
\[
 \|\nabla p_N\|_2^2=\int z\nabla(h\cdot u)\cdot\nabla p_N\,du
 \le H\|z\|_2\|\nabla p_N\|_2 .
\]
所以 \(z\in H^1\)，进而 \(g=z/w\in H^1\)。用光滑多项式在 \(H^1\) 中逼近 \(g\) 并在弱方程中代入，得到 \(\int w|\nabla g|^2=0\)。单边球连通，\(g\) 在该边上为常数。固定端点时，带内原密度处处严格正且与积 Haar 等价。逐边消去所有可动坐标，剩下的正交补恰为端点函数。这证明了式 (4)。对规范不变 \(f\) 可把每个试项作顶点 Haar 平均，保持响应并降低平方成本。

还有一个只需原中央响应的版本。把中央空间片也固定，令 \(\mathcal U_{\rm out}\) 只使用剩下的可动边，试函数仍可读整带。上段证明原样给出
\[
\inf_{U\in\mathcal U_{\rm out}} E(S+U)^2
=\|E[S\mid X_{-m},X_0,X_m]\|_2^2 . \tag{5}
\]
所有 \(U\) 都有 \(E fU=0\)。因此可在完整保留既有两臂响应的同时，只训练压低成本的带内词。式 (3) 是一个显式选择。这类试词可以沿用中心读数并测原作用的成本交叉项。若式 (4) 里的中央试词同时读两臂，则要另行结算 \(E f S\) 的条件插入，直接把单侧源乘到同侧任意得分会产生偏差。式 (4) 给有限盒极限，尚缺控制随阶、体积和格距的逼近速度。单纯平移同一空间得分所受的限制见 [TIME_CAP.md](TIME_CAP.md)。

## 有理复算

单边控制直接在单项式基上组装式 (2) 和单边得分界的矩阵。角扇区 \(\ell\) 的零场偶矩从 1 开始，\(m_{j+2}/m_j=(j+1)/(j+2\ell+4)\)。倾斜因子取 144 阶 Taylor 多项式，加几何尾及向下舍入误差。对每个矩阵从对角扣去维数乘最大逐项误差，用有理消元核验正性。混合控制同时容许两条边各自试函数依赖两条边，直接检验完整带符号成本。五个外场的 200 个单边矩阵、六个双边矩阵是有限校验，任意次数结论由上文证明。

~~~sh
python3 -B -m scalar.shear_local_score_cost controls
python3 -B -m scalar.shear_local_score_cost factor 2.299188 2.299188 3 2
python3 -B -m scalar.shear_local_score_cost neighbor 2.299188 2.299188 3 2
python3 -B -m scalar.shear_local_score_cost words 2.299188 2.299188 -- 1 -1/3 1/8
python3 -B -m scalar.shear_bridge_neighbor fixture
python3 -B -m scalar.shear_bridge_neighbor row --target 1/4 -- 1 -1/3 1/8
~~~
