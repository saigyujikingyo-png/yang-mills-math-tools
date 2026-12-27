# 原格的二阶下界和嵌套正谱窗

以下沿用[输入 (54)–(60)](../physical-stride168/INPUT.md) 中的工作圆、谱、边架及乘子。所有矩阵平方取 Hilbert–Schmidt 范数。[WF6–9](../physical-forms162/README.md) 的星形关系可由点规沿轨道微分直接得到。下文补上远边对的计费与混合项。这里的 \(R\) 专指 [SU15、SU20a](../physical-screen165/README.md) 的截断半径。

## 1　一个与 \(\beta\) 无关的有理平方和

令 \(v\) 为点规等变一形式，\(H_{eg}=\nabla_g v_e\)。先不要求闭。按右标架 \(\dot U_e=v_eU_e\)，\(D_U z\) 在 \(e=(x,y)\) 上为 \(z_x-\operatorname{Ad}_{U_e}z_y\)。点规等变性给
\[
 (H D_U z)_e=[z_x+\operatorname{Ad}_{U_e}z_y,v_e]/2 .
 \tag{N1}
\]
外微分范数按无序对计，因而对异边 \(e,h\) 有
\(\sum_{\{e,h\}}|H_{eh}-H_{he}^{\top}|^2\le |dv|^2\)。令 \(J=\sum_e|H_{ee}|^2\)，\(T=\sum_{e\ne g,\ e\cap g\ne\varnothing}|H_{eg}|^2\)。下式对任意场、任意各周期至少六的四维格成立。
\[
 \boxed{\quad |H|^2+3|dv|^2\ \ge\ J+\frac{44}{39}\,T .\quad}
 \tag{N2}
\]

**远边的权。** 固定输出边 \(e\)。不碰两端的输入边 \(h\) 称远边。若两边间只有一条直接相接的桥边 \(g\)，则按轴分两类特殊有序对。

* \(e\parallel g,\ h\perp g\) 取 \(w_{eh}=20/23\)。
* \(e\perp g,\ h\parallel g\) 取 \(w_{eh}=9/8\)。

其余取一。倒过来正好交换上面两类。第一类的 \(X=H_{eh},Y=H_{he}^\top\) 逐项满足
\[
 |X|^2+|Y|^2+3|X-Y|^2-\frac{20}{23}|X|^2-\frac98|Y|^2
       =\frac1{184}|24X-23Y|^2 .
 \tag{N3}
\]
所以远边可按此权分给各行。若只用于精确梯度，\(X=Y\)，这一对的剩余为 \(|X|^2/184\)。

**从第一圈延长一步。** 把 \(e\) 的两个端点暂写作 \(0,\hat 1\)。另外十四个近邻 \(z\) 各有一根桥 \(g\) 从近端点 \(c\) 指向它。称 \(z\) 轴向或横向，分别有二个、十二个。再取直行一步的点 \(z'=2z-c\)。给第一圈任意三色列 \(q_z\)，在 \(z'\) 上放经直行边搬去的 \(\gamma_z q_z\)，其中轴向 \(\gamma=1/9\)、横向 \(\gamma=1/10\)，其余点放零。记扩张为 \(E q\)，\(D_F\) 只取远边。则
\[
 \sum_{h\ {\rm 远}} w_{eh}^{-1}|(D_F E q)_h|^2
                       \le \frac{39}{5}\sum_z |q_z|^2 .
 \tag{N4}
\]

核算如下。\(z'\) 只遇到一个第一圈点 \(z\)。其余七个邻接中至多一个也是延长点，只可能是同一横移匹配，轴向在周期六也可能匹配。匹配用 \(|u-Ov|^2\le2|u|^2+2|v|^2\)，\(O\) 为等距搬运。故每个延长点除来边外最多付 \(8\gamma^2\)。第一圈的轴向点除桥、延长边外有六条第一类边，未遇别的第一圈点。横向点除桥、延长边外有六条权一的边，其中一条接匹配点，合计至多七份。横向延长边是第二类，轴向延长边权一。因此每个 \(z\) 的费用系数分别为
\[
 6\frac{23}{20}+(1-1/9)^2+8/9^2=\frac{701}{90}<\frac{39}5,\qquad
 7+\frac89(1-1/10)^2+8/10^2=\frac{39}5 .
\]
这一步保留了两个相邻面上的全部共边。延长点向外的边按其真实存在计入，未给裸格加边界条件。

对 \(E q\) 应用 N1。右侧为零。除远边外恰有十四个块 \(H_{eg}\) 各乘一个正交搬运及 \(q_z\)。故这十四个块组成的行等于 \(-H_{e,F}D_F E\) 乘一个块正交阵。N4 的对偶、逐输出颜色相加给
\[
 \sum_{g\ne e,\ e\cap g\ne\varnothing}|H_{eg}|^2
       \le (39/5)\sum_{h\ {\rm 远}} w_{eh}|H_{eh}|^2 .
\]
求和再用 N3 得 N2。上述常数是权重搜索的一组有理可行解。只在所列两个权及直行延长的放宽内取值，不主张最优。

**回到星形。** 精确梯度 \(v=df\) 要求 \(f\) 点规不变。此时 \(H=H^\top\)。八边全朝外，在该点的架上 \(\sum_j H_{ij}=F_i,\ F_i z=[z,v_i]/2\)。令 \(K_{ij},S_{ij}\) 为每个三阶色块的反对称和对称部。\(K_{ji}=-K_{ij},\sum_j K_{ij}=F_i\)，故
\[
 \sum_{i\ne j}|K_{ij}|^2=\frac14\sum_i|F_i|^2+
           \sum_{i\ne j}|K_{ij}-(F_i-F_j)/8|^2 ,
 \qquad
 \sum_{j\ne i}|S_{ij}|^2\ge |H_{ii}|^2/7 .
\]
后一式的余项是 \(\sum_{j\ne i}|S_{ij}+H_{ii}/7|^2\)。因 \(|F_i|^2=2|v_i|^2\)，每边有两端，得 \(T\ge |v|^2+2J/7\)。于是
\[
 \boxed{\ |\nabla^2 f|^2\ \ge\ (44/39)|df|^2+(361/273)J \ } .
 \tag{N5}
\]
与 WF9 相比两项各增 \(1/312,1/1092\)。WF22 中的 \(25/8\) 变为 \(122/39\)，WF17a 中 \(33/8\) 变为 \(161/39\)。

**局部加权。** 对任意非负边权 \(\chi\)，置
\(m_x=\min\{\chi_e:\operatorname{dist}(x,e)\le3\}\)，其中距离取到较近端点的图距离。对精确梯度有
\[
 \sum_e\chi_e\sum_g |H_{eg}|^2
 \ge\sum_e\chi_e|H_{ee}|^2+
 \frac{44}{39}\sum_x m_x\sum_{e\ni x}
                \left(|v_e|^2/2+|H_{ee}|^2/7\right).
 \tag{N6}
\]
确实，先试 \(\chi=\mathbf1_D\)。仅给 \(m_x=1\) 的星形计 \(T\)，凡这些星的出边 \(e\) 所需 N3 的倒序行都在 \(D\) 内。未配对的普通远边权一。给这些行使用 N4 所需的总远边能量因而不超 \(D\) 上预算。共点异边每个有序对只归一个星。最后对 \(\mathbf1_{\chi>s}\) 积分。这里没有将 \(\chi\,df\) 当作精确形式。尤其原乘子在固定步长上差 \(O(1/R)\)，所以 N6 给 \( (44/39)\sum\chi_e|v_e|^2-O(|v|^2/R)\) 的下端，不要求控制 \(|H|\) 的全场上确界。

## 2　原乘子的两个平方根估计

取 \(0<a<b\) 固定，\(E=Z_*H_1\)，\(u\) 为 \([a,b]\) 内任一点规等变精确梯度。令 \(s_e=\sqrt{\chi_e}\)，\(\chi=1-\bar W\) 保留原共同档与双套锚。对同一谱窗任意 \(v\)，在 [SU9–15、20a、24](../physical-screen165/README.md) 与 [PF13](../physical-force163/README.md) 前提下，
\[
 \big\|(\nabla s)\otimes v\big\|\le \epsilon_\beta\|v\|,\qquad
 |s_e-s_g|\le C/R\quad(e,g\text{ 共点或共面}),\qquad
 \epsilon_\beta=C\beta^{-1/8}\log\beta .
 \tag{N7}
\]
第一个估计用原律积分，第二个逐场。全平移平均对第二个估计有用。

**配置导数。** SU9 的固定光滑函数满足
\(|\vartheta'|^2\le C\vartheta(1-\vartheta)\)。分别给 \(\vartheta\) 和 \(1-\vartheta\) 用非负函数的二阶 Taylor 上界即得。按 SU10、20a，对 SU11 中每个小因子 \(d_j\) 有
\[
 |d d_j|^2\le C d_j(1-d_j)
 [\beta^{-1/4}\log^2\beta+\beta\mathbf1_{\mathcal F_e(R)}]
\]
在它参与边 \(e\) 的大盒中成立，力事件的固定邻域可放大。对 \(P=\prod_j(1-d_j)\)，在每根配置边导数有界重叠，故 \(|dP|^2/P\) 只需把方括号乘以常数和 \(\sum_j d_j\prod_{l\ne j}(1-d_l)\le1\)。比值零处按零取。每一布局的 \(1-W(e)\) 是有界多个 \(1-\psi+\psi P\) 的积，\(\psi\) 不读配置，故同界传给 \(|d(1-W)|^2/(1-W)\)。用 Cauchy 传给平均。由 PF13 在 \([0,1]\) 及 \(O(R^4)\) 个偏移的力尾，事件项积分为 \(O(\beta^C e^{-c\log^2\beta})\|v\|^2\)。这给第一式。平方根的弱导数可由加小正数后取极限得到。

**空间差。** 不能从 SU13 的一次差直接开根得到 N7。对一套布局和一个固定的点群元素，把 \(e,g\) 对应的位置写为 \(p,p+d\)，\(|d|\le C\)，用同一位移延拓成 \(p+jd\)，\(j\in\mathbb Z\)。若用正边起点，反向后各用自己的新起点，位移仍不随平移而变。把 [SV5](../physical-survival164/README.md) 的标量函数 \(\prod_y(1-a_y\psi_y)\) 在这些位置取值，再按所有布局平移和点群平均，记为 \(F(j)\)。有 \(F(0)=\chi_e,F(1)=\chi_g\)。每个布局中 \(a_y\) 固定，单个 \(\psi_y\) 是距轴平行大盒的最大范数距离上的线性坡，二阶差只在有限张分片超平面的固定厚邻域内可能非零，每盒至多 \(C R^3\) 个平移位置。盒数 \(O(L^4/R^4)\)，任一点参与有界多盒。故在全部平移中命中折点的比例至多 \(C/R\)，该处二阶差至多 \(C/R\)。乘积中两份一次差的费用处处 \(O(1/R^2)\)。这证明 \(|\Delta^2 F|\le K/R^2\)，不需假定平移后的 \(a_y\) 与位置独立。

若 \(d_0=F(1)-F(0)>0\)，向左推 \(k\) 步得 \(0\le F(0)-kd_0+Kk(k+1)/(2R^2)\)。在 \(d_0 R^2\ge4K\) 时取 \(k=\lfloor d_0 R^2/(2K)\rfloor\)，其余用 \(d_0\le F(1)\)。两种情形均有 \(d_0^2\le C F(1)/R^2\)。反向同理，给 N7。此证明沿用 SV5 的距离坡和全平移平均。仅有一次 Lipschitz 界、或只取某一个布局时不作这项推断。

## 3　对谱窗下端求积，保留混合导数

对每个 \(0\le t\le b\)，取 \(u_t=\mathbf1_{[\max(t,a),b]}(E)u,\ r_t=E^{-1}u_t,\ w_t=\chi u_t\)。\(t\) 是无量纲窗下端。所有 \(A_i(t)\) 逐字按 (58) 由 \(r_t,u_t,w_t\) 形成。仍有
\[
 A_{1a}(t)+A_{1b}(t)+A_2(t)+A_3(t)+A_4(t)
                    =(\beta/Z_*)\langle u_t,\chi u_t\rangle .
 \tag{N8}
\]
因为 \(H_1r_t=u_t/Z_*\)，将一阶导数移到 \(w_t\) 得两项，作用 Hessian 由 WF21 极化。若 \(u=u_z\)，这里用的是同一 \(z\) 的所有嵌套窗。

对任意固定线性测试 \(T\) 写
\[
 {\cal I}(T)=\tfrac12\|Tu\|^2+\int_0^b t\|Tr_t\|^2\,dt,\qquad
 \int_0^b\langle T r_t,T u_t\rangle\,dt={\cal I}(T).
 \tag{N9}
\]
在两个谱值 \(\lambda\le\mu\) 上，左边的对称系数恰为 \((1+\lambda/\mu)/2\)，等于右边的系数。也可直接用
\(u_t=t r_t+\int_t^b r_q\,dq,\ u=\int_0^b r_t\,dt\)。后两式和 \(r_t=r_0\) 于 \(0\le t\le a\) 还给
\[
 \int_0^b \|Tr_t\|^2\,dt\le (2/a){\cal I}(T),\quad
 \int_0^b \|Tu_t\|^2\,dt\le 4b{\cal I}(T),\qquad
 {\cal I}(T)\ge d_{ab}\|Tu\|^2,\quad
 d_{ab}=\frac12+\frac1{2+\log(b/a)} .
 \tag{N10}
\]
末式在 \((0,a)\) 用常值，将 \(aTr_0\) 与 \(\int_a^b Tr_t\,dt\) 合并用加权 Cauchy，权倒数的总费用为 \(2+\log(b/a)\)。同样 \({\cal I}(I)=\|u\|^2\)。有限格内这些谱窗仅取有限多个不同值，积分等于有限加权和。

在只知道谱区间与线性测试的条件下，N10 的系数不能增大。设不同谱值 \(\lambda_1<\cdots<\lambda_n\) 并置 \(\lambda_0=0\)。逐个台阶作 Cauchy 给出更精确的系数
\[
 \frac12+\left(2\sum_{i=1}^n
                \frac{\lambda_i-\lambda_{i-1}}{\lambda_i+\lambda_{i-1}}\right)^{-1}.
\]
确实，\(Tr_t=y_i\) 在该台阶上常值，第二项积分是 \(\tfrac12\sum_i(\lambda_i^2-\lambda_{i-1}^2)\|y_i\|^2\)，且 \(Tu=\sum_i(\lambda_i-\lambda_{i-1})y_i\)。一维输出取 \(y_i=1/(\lambda_i+\lambda_{i-1})\)，最后补 \(y_{n+1}=0\)，令第 \(i\) 个谱投影对 \(Tu\) 的贡献恰为 \(\lambda_i(y_i-y_{i+1})\)，便取等。首项权为二，以后各项之和在 \([a,b]\) 的加密分划上趋于 \(\log(b/a)\)。这项最优性只涉及 N10 的谱代数。

令 \(m_p=\max_{e\in p}s_e\)，并设
\[
 T_1 v=s\nabla v,\quad T_2 v=s v,\quad
 (T_3 v)_p=\sqrt{\beta(c_p)_+}\,m_p C_p(v),\qquad
 B_j={\cal I}(T_j),\qquad P=B_1+2B_2+B_3 .
\]
\(T_1\) 只在输出行乘 \(s\)。由 SU13，在 \(m_p>0\) 的面上 \(c_p>0\)。有
\[
 \begin{aligned}
 &\int A_{1a}=B_1,\qquad \int A_2=2B_2,\\
 &\left|\int A_{1b}\right|
   \le\int|A_{1b}|\le 2\epsilon_\beta\sqrt{2b/a}\,\sqrt{B_1}\,\|u\|,\\
 &\left|\int A_3-B_3\right|
   \le C_{a,b}\frac{\sqrt\beta}{R}\sqrt{B_3}\,\|u\|.
 \end{aligned}\tag{N11}
\]
第一行是 N9。第二行保留 \(d\chi=2s\,ds\)，用 N7、N10。第三行先逐面写
\(C_p(\chi u_t)=m_p^2 C_p(u_t)+\sum_{e\in p}(\chi_e-m_p^2)u'_{t,e}\)，
误差系数绝对值至多 \(2C m_p/R\)。再用每边只入六张面、N9 和 N10。这里没有把残差按 \(\beta/Z_*\) 计小。

令 \(\delta_\beta=\epsilon_\beta+\sqrt\beta/R\)，由 SU15、24 有 \(\delta_\beta\to0\)。N8–11 给
\[
 \boxed{\ 
 \left|-\int_0^b A_4(t)\,dt-P\right|
 \le C_{a,b}\delta_\beta\sqrt{P}\|u\|+
                 b(\beta/Z_*)\|u\|^2.\ }
 \tag{N12}
\]
由 N6 即有 \(B_1\ge (44/39) B_2-O(R^{-1})\|u\|^2\)。即便 \(P\) 无上界，用 Young 保留 \(1-O_{a,b}(\delta_\beta)\) 倍的 \(P\)，得到
\[
 -\int A_4\ \ge\
 (122/39)B_2+(1-o(1))B_3-o(1)\|u\|^2
 \ \ge\ (122/39)d_{ab}\langle u,\chi u\rangle-o(1)\|u\|^2 .
 \tag{N13}
\]
N11 对 \(A_{1b}\) 的估计可比 \(\beta/Z_*\) 大很多。它只对正费用的主阶有效。

## 4　采用第 165 轮的平坦区输入

再采用 [BA4–6](../physical-balance165/README.md)，面取正正方向和左下基点。对 \(v\) 在此精确正窗内，令
\[
 P_0(v)=\|\nabla(sv)\|^2+2\|sv\|^2+
              \beta E_\rho\sum_p c_p |C_p(sv)|^2,\qquad
 A(y)=2\|y\|^2+\|\textstyle\sum_i y_i\|^2 .
\]
N7 及逐面比较给
\[
 \left|\sqrt{P_0(v)}-
 \sqrt{\|T_1v\|^2+2\|T_2v\|^2+\|T_3v\|^2}\right|
                        \le C\delta_\beta\|v\|.
\]
再有
\[
 \beta\mathfrak h(sv)+\beta\|D_U^*(s v)\|^2
     \le C(\beta b/Z_*+\delta_\beta^2)\|v\|^2 .
 \tag{N14}
\]
第一项用 SV7、\(H_1 v\) 的强界、每行十八个邻块和 N7，第二项由 \(D_U^* v=0\) 在星形上减同一标量。SU13 给在支撑附近的平坦区。平方根如须光滑，先用 \(\sqrt{\chi+\eta}-\sqrt{\eta}\) 在每个有限格上取足够小的 \(\eta\)，在 \(H^1\) 中收敛且支撑不增，可按列取任意所需精度。对 \(\|v\|=1\)，若 \(\|s v\|\) 有正下端，归一化后直接适用 BA6，再以 WF4、21 换回 \(P_0\)。若 \(\|s v\|\to0\)，右侧主项趋零，\(P_0\ge0\) 即够。以反例子列得一致的
\[
 P_0(v)\ \ge\ 32g_4\|sv\|^2+A(sv)-o(1)\|v\|^2 .
\]
代入 N9、12，按 Young 吸收开根误差。写 \(T_\Sigma v=\sum_i(sv)_i\)，得到
\[
 \boxed{\quad -\int_0^b A_4(t)\,dt\
    \ge (32g_4+2)B_2+{\cal I}(T_\Sigma)-o(1)\|u\|^2
    \ge (32g_4+2)d_{ab}\langle u,\chi u\rangle-o(1)\|u\|^2 .\quad}
 \tag{N15}
\]
\(g_4=\int_{[-\pi,\pi]^4}(\sum_i(2-2\cos k_i))^{-1}dk/(2\pi)^4\)。这个加强依赖 BA6 的原稿。仅用有理胞元和 N7 即可用 N13。

若 (60) 左端有固定正余量，\(0\preceq G_{a,b}\preceq bI\) 保证在同一个 \(\Omega(X)\) 维系数空间上 \(G_{a,b}\succeq c_0 I\)。用 (55) 的迹再删更小固定比例，可同时保住 (56) 和 \(f_z\) 的范数。N13 或 N15 在这个空间上对**同一个矩阵积分**给正下端。\(p_*\) 在候选子列有正下端时可先选固定 \(a,b\) 取得这个余量。反之，若上述矩阵在所有这些固定窗中都只有 \(o(X)\) 个超过任意固定正数的根，便排除该正失配子列。未证明其实际根数上端。

**固定窗红队。** 单个窗上即使 \(Q=T^*T\succeq0\)，也可能有 \(\langle T E^{-1}u,Tu\rangle<0\)。例取 \(E=\operatorname{diag}(1,4), Tu=u_1+u_2,u=(1,-2)\)，该值为 \(-1/2\)，N9 的积分为 \(5/2\)。故不能由 N15 断言 \(t=0\) 满足同一下端，也不能把随 \(z\) 选出的 \(t\) 作为共同窗。此例只检验谱代数。

