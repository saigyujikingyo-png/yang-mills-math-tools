# 加权真空的上端和有限格中心分裂的指数上界

沿用 [AXIS](AXIS.md) 的有界长宽比、\(F_0,{\cal D},U_i,d_i,S_i\)。写
\[
 h=\beta^{-1/2},\qquad 4\le L_i\le L\le h^{-1/50},\qquad
 \Lambda=e^{-F_0},\qquad \mathcal Z=Z(G)^3 .
\]
\(B_h\) 为 [第 71 轮 (1002)](../small-flat71/TRANSFER.md) 的原未投影正核，\(T_h=P B_h P\)，其中 \(P\) 是全部站点的 Gauss 投影。首值 \(\lambda_0\) 相同，取严格正且二范数一的真实首态 \(\psi\)。按
\(\mathcal U_z f(X)=f(z^{-1}X)\)
取一条非平凡中心特征标 \(\chi=\prod_i\chi_i\)，\(\lambda_\chi\) 为该**物理**子空间的最大谱值，令
\[
 S_{\chi,L}=\min_{i,\ z\in Z:\ \chi_i(z)\ne1} S_i(z).
\]
这是有统一正下端和有限上端的一张有限表。本页证明
\[
   \liminf_{h\downarrow0}
       \left\{-h\log(1-\lambda_\chi/\lambda_0)-S_{\chi,L}\right\}\ge0 .
                                                                    \tag{7}
\]
取任意满足上述增长和长宽比的格序列，不要求 \(S_{\chi,L}\) 本身有极限。

## 1　按轴构造光滑权

固定一条轴，置 \(r_i(g)=\min_{z\in Z}d_i(g,z)\)。这是普通群距离下一致 Lipschitz 的类函数，对中心平移不变，且几乎处处满足
\[
 |\nabla r_i(g)|\le\frac{\sqrt V}{L_i}\sqrt{2U_i(g)} .
\]
这是 (5) 沿短线的上端。对每个充分小的固定 \(\epsilon>0\)，可取光滑的非负函数 \(a_i\)，满足
\[
 \|a_i-r_i\|_\infty\le C\epsilon,\quad
 \|a_i\|_{C^2}\le C_\epsilon,\quad
 |\nabla a_i|^2/2\le(1-\epsilon)\frac V{L_i^2}U_i,\quad
 a_i(g)=0\quad(\operatorname{dist}(g,Z)\le c_\epsilon).
\]
具体先取 \((r_i-2\epsilon)_+\)，再在群上以半径充分小的共轭不变光滑正密度卷积，并乘 \(1-2\epsilon\)。梯度积分只碰到中心外距离 \(\ge c_\epsilon\) 的点。在这部分 \(\sqrt{V U_i}/L_i\) 有一致正下界和一致连续模，由 (4)。所以半径可只依 \(\epsilon\)、群及长宽比选取。卷积可始终用同一群上的 Haar 积分。

定义
\[
 \phi(X)=M_i^{-1}\sum_y a_i(H_{i,y}(X)).
\]
每个轴向边恰在一份绕圈内，微分是等距搬运。由 (2)
\[
       |\nabla\phi|^2/2\le (1-\epsilon){\cal D}(X),\qquad
       \|\nabla\phi\|_\infty\le C L^{-1/2},\qquad
       \|\operatorname{Hess}\phi\|_{\rm op}\le C_\epsilon .           \tag{8}
\]
首式实际用 \(M_i^{-1}\sum U_i(H)\) 即可。二阶界可按每根绕圈单独求，单圈的二阶型受 \(C_\epsilon(\sum_{\rm line}|v_e|)^2\) 控制，平均后至多 \(C_\epsilon L_i/M_i\) 乘总模平方。若 \(\phi>0\)，至少一圈离中心有固定距离，故 \({\cal D}(X)\ge c_\epsilon/(L M_i)\ge c'_\epsilon L^{-3}\)。

## 2　倾斜电步的局部算子范数

取每边直径 \(r=h^{4/5}\) 的乘积分块，\(\chi_\alpha\) 为 [第 71 轮 (1004)](../small-flat71/TRANSFER.md) 的实非负平方和一。记 \(B^\phi=e^{\phi/h}B_he^{-\phi/h}\)。若图内任取中心 \(X_*\)，且各面弦距最大值 \(q(X_*)\le C_1 r\)，则同一图的两侧限制满足
\[
 \log\|1_{\rm chart}B^\phi 1_{\rm chart}\|
    \le -F_0-{\cal D}(X_*)+\tfrac12|\nabla\phi(X_*)|^2
                      +O_\epsilon(V h^{2/5}).                        \tag{9}
\]
若有一点 \(q>C_1r\)，取 \(C_1\) 足够大，整图 \(q>r\)。用真实磁强度上端 \(e^{-c r^2/h^2}\) 和
\(\exp(|\phi(X)-\phi(Y)|/h)\le C\exp(E(X,Y)/(2h^2))\)，
电半耦合卷积只再付 \(e^{C V}\)。这里 \(E\) 是边弦平方和的一半。故这类图上界更小，至多 \(\Lambda e^{-c' h^{-2/5}}\)。同类近图和远图均按原未投影算子算。

证明 (9)。以根 \(X_*\) 的逐边等距指数图坐标 \(h w,h w'\) 表示，图中心不要求驻点。以 Lebesgue 体积酉搬运后，密度和电归一常数对标准 Gaussian 的对数误差 \(O(Vr^2+Vh^2)\)。电弦价的二次近似误差为 \(O(Vr^3/h^2)\)。磁面用真实面群积的**一次**近似作模平方。一次式是 \(b+C_*w\)，其中 \(b\) 为面弦除 \(h\)，\(C_*\) 为面微分，必要时乘固定等距变换进实矩阵空间。磁指数单端误差亦是 \(O(Vr^3/h^2)\)，因每个面线性余项 \(O(r^2)\)，整个弦长 \(O(r)\)。权的线性近似是 \(\zeta\cdot(w-w')\)，\(\zeta=\nabla\phi(X_*)\)，误差 \(O_\epsilon(Vr^2/h)\)。因此点态只需控制下面的高斯核，误差为正乘因子，
\[
 e^{-|b+C_*w|^2/4}\,g_1(w-w') e^{\zeta\cdot(w-w')}
                                      e^{-|b+C_*w'|^2/4}.
\]
此处 \(g_1\) 是单位协方差的完整 Gaussian 密度。将 \(b\) 正交分解到 \({\rm ran}(C_*)\) 和垂直部分，前者用共同平移消去，后者只让范数下降。正核可扩展到全欧氏空间。中间卷积的 Fourier 乘子为
\(e^{|\zeta|^2/2} e^{-|p|^2/2}\) 乘一个模一相位。对任意左右测试函数，用乘子模本身作权 Cauchy，得到范数至多
\[
      \exp\{|\zeta|^2/2-\tfrac12\operatorname{Tr}\omega(C_*^*C_*)\}.
\]
最后一步是一维 Gaussian 振子的张量积，也包括零特征方向的范数一。使用 [第 71 轮 (1016)](../small-flat71/SPECTRAL.md)，或直接由 (1011)–(1012) 及 \(1/2\) Hölder 性得
\(\tfrac12\operatorname{Tr}\omega(C_*^*C_*)\ge F_0+{\cal D}(X_*)-C V\sqrt{q(X_*)}\)。合并得 (9)。本步骤若只对倾斜的绝对指数作 Young 上界，梯度平方前的精确 \(1/2\) 将不再有保证。

## 3　真空加权质量

令 \(F=e^{\phi/h}\psi\)，则 \(\langle F,B^\phi F\rangle=\lambda_0\|F\|^2\)。在这份正积分上，
\[
   \int F(X)B^\phi(X,Y)F(Y)\,E(X,Y)\,dX\,dY
                         \le C V h^2\lambda_0\|F\|^2 .
\]
确实把被积量中的 \(E\) 换成 \(e^{E/(4h^2)}\) 时，权的线性上端及 \(h\) 的电归一使范数至多 \(e^{CV}\)。按 \(\lambda_0\ge e^{-C V}\) 归一后取 Jensen 即可。因此 (1004) 的分块相对误差 \(O(V h^2/r^2)=O(V h^{2/5})\)。本论证不使用对非自伴倾斜算子的谱极值原理。

若图中有一点 \(\phi>0\)，可以用该点作 (9) 的中心，按 (8) 得额外损失至少 \(c_\epsilon L^{-3}\)。其他图不收费。将各图用 \(\sum\chi_\alpha^2=1\) 合并，并由 [第 71 轮 (1035)](../small-flat71/GAP.md) 用
\(|\log(\lambda_0/\Lambda)|\le C L^3h^{2/3}\)，得到
\[
 c_\epsilon L^{-3}\,\|1_{\{\phi>0\}}F\|^2
           \le C_\epsilon(V h^{2/5}+L^3 h^{2/3})\|F\|^2 .
\]
因为 \(L\le h^{-1/50}\)，右端系数是 \(o_\epsilon(L^{-3})\)。在余下部分 \(F=\psi\)，所以
\[
                        \|e^{\phi/h}\psi\|^2\le2 .                  \tag{10}
\]
先固定 \(\epsilon\) 再令 \(h\) 小。此界对每条轴分别给出，不把三个指数乘起来。

## 4　只在不同角色值之间断开

对每个 \(H=H_{i,0}\) 找出 \(d_i(H,z)\) 最小的所有 \(z\in Z\)，以 \(\overline{\chi_i(z)}\) 的均值作为 \(p_i(H)\)，对平凡 \(\chi_i\) 取一。\(p(X)=\prod_i p_i(H_{i,0})\) 是有界、规范不变的可测函数，且 \(p\psi\) 属于目标中心扇区。由 (1032)、(1035)，任意固定小中心井并集外的 \(\psi^2\) 质量趋零。各井附近最近点唯一，故 \(\|p\psi\|^2\to1\)。

对任意 \(X,Y\) 满足
\[
 q(X),q(Y)\le h^{1/3},\qquad
                  \left(\sum_e|X_e-Y_e|^2\right)^{1/2}\le h^{1/3},
\]
同轴两场的绕圈距至多 \(C\sqrt{L}h^{1/3}\)。同场任意两平行绕圈取适当共轭后距离至多 \(C L^2 h^{1/3}\)。后一式沿相邻线一次相差一排原面，逐次望远得到，未要求表平坦。若 \(p(X)\ne p(Y)\)，总有一条轴对应两个最近中心 \(z,z'\)，且 \(\chi_i(z)\ne\chi_i(z')\)。两点在该轴到最近中心的 \(d_i\) 距离之和至少为 \(S_{\chi,L}-o(1)\)，而两距离互差 \(o(1)\)。这也包括出现并列和平均值的情形。因 \(d_i\) 在普通群距离下一致 Lipschitz，故在这条轴上
\[
  \phi(X),\phi(Y)\ \ge\ S_{\chi,L}/2-C\epsilon-o(1).
\]
其余 \(X,Y\) 只要有一个大面或大步，就由**原始**电磁价给核算子上端 \(e^{CV-c h^{-4/3}}\)，在本尺度可忽略。由真空变换恒等式
\[
 1-\lambda_\chi/\lambda_0
 \le\frac{\iint\psi(X)B_h(X,Y)\psi(Y)|p(X)-p(Y)|^2\,dX\,dY}
                 {2\lambda_0\|p\psi\|^2}.
\]
在好对上按三个可能轴求和，分别用 (10) 及 \(\|B_h\|=\lambda_0\)，得到上端 \(O(1)\exp[-(S_{\chi,L}-C\epsilon-o(1))/h]\)。取下极限再令 \(\epsilon\downarrow0\) 即 (7)。
