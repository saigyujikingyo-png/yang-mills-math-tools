# 中心作用与真实转移的压缩

接 [FAST (1)–(10)](FAST.md)。记 \(\mathcal Z=Z(G)^3\)，元素 \(a\) 在原三条空间缝上分别乘中心元素。该作用保留全部空间面、电权和规约。对特征标 \(\chi\) 取 \(\mathcal H_\chi\) 为物理波函数的 \(\chi\) 等型空间。标号的约定是 \(f(aX)=\chi(a) f(X)\)。真实转移唯一正首态在平凡等型。[CENTRE](../small-flat71/CENTRE.md) 的酉算子以逆映射定义特征标，两边以复共轭换标即可。

## 1　相对漏出

用 [COLLAR (S18)–(S19)](../small-frame71/COLLAR.md) 的中心图作余弦切分 \(\chi_a\)。取值 1 至 \(\|y\|=R_*/2\)，在 \(R_*\) 降到零。设 \(\chi_e\) 为余下的正弦函数，角速度 \(O(1/R_*)\)。这里下标 \(e\) 表井外，单位井写作 \(\mathbf1\)。于是
\[
 \sum_a\chi_a^2+\chi_e^2=1,\qquad
 \sum_{\alpha\in\mathcal Z\cup\{e\}}
   |\chi_\alpha(X)-\chi_\alpha(Y)|^2
    \le C R_*^{-2}\sum_{\rm edges}|X_i-Y_i|^2 .
 \tag{11}
\]
在井外支撑上原场至任何中心轨道的乘积弦距至少为 \(c R_*\)。特别是 [ROOTS (1019)](../small-flat71/ROOTS.md) 的加权最大距离至少为 \(\rho=c'R_*/\sqrt V\)。故 [GAP (1033)](../small-flat71/GAP.md) 在该支撑给出
\[
 \langle f_e,T_\beta f_e\rangle
   \le\Lambda(1-c R_* /(L\sqrt V))\|f_e\|^2 .
 \tag{12}
\]
尺寸条件由 \(L^{12}\rho^{-3}/\beta\le C L^{33/2}\beta^{-1/4}=o(1)\) 满足。这里的禁区估计使用三条空间绕向的伴随运输。即使平坦表示在非单连通群内不能同时对角化成极大环面，仍在其适用范围。

(11) 的相对切分误差为
\[
 \left|\langle f,T_\beta f\rangle-
  \sum_\alpha\langle\chi_\alpha f,T_\beta\chi_\alpha f\rangle\right|
      \le C\Lambda \frac{V}{\beta R_*^2}\|f\|^2 .
 \tag{13}
\]
为说明归一，规不变输入和所有切分函数均可直接用未投影正核 \(B_\beta\)。将 \(|f|\) 归一化为 1，令 \(E=\tfrac12\sum_{\rm edges}|X_i-Y_i|^2\)。差核受 \(C E B_\beta/R_*^2\) 支配。将两端 \(|f|\) 的联合质量在 \(E\le C_0 V/\beta\) 与补集切开。第一部用 \(\|B_\beta\|\le2\Lambda\)，由 GAP (1032) 已得。第二部用
\[
 E B_\beta\,1_{\beta E>C_0 V}
      \le (C/\beta)e^{-C_0 V/4}(z_{\beta/2}/z_\beta)^{3V}
                     B_{\beta/2} .
\]
因 \(\|B_{\beta/2}\|\le1\)、\(z_{\beta/2}/z_\beta\le C\)、\(\Lambda\ge e^{-C V}\)，取足够大的 \(C_0\) 即得 (13)。由 \(V/(\beta R_*^2)\le L^3\beta^{-1/2}\)，右侧相对系数为 \(o(\kappa)\)。

## 2　每个中心等型恰保留一个慢空间

在 \(\mathcal H_\chi\) 上定义收缩
\[
 {\cal J}f=|\mathcal Z|^{1/2}
    (I\otimes\langle\psi|)\,{\cal U}(\chi_{\mathbf1} f)
       \ \in L^2(\Omega_\beta)^{\operatorname{Ad}G}.
 \tag{14}
\]
对所有井，切分后范数相同，快基态投影后也只相差 \(\chi(a)\)。余下共轭条件使慢空间只含同时共轭不变量。将 (9)、(11)–(13) 合并，得到
\[
 \boxed{\quad
 I-\Lambda^{-1}T_\beta
 \ \succeq\ {\cal J}^*(I-A_\kappa){\cal J}
        +\eta_\beta(I-{\cal J}^*{\cal J})-\delta_\beta I ,
 \qquad
 \eta_\beta=\frac{c R_*}{L\sqrt V},\quad
 \delta_\beta=C L^{11}\beta^{-1/2} .
 \quad} \tag{15}
\]
\(I-{\cal J}^*{\cal J}\) 计入井外质量和每个井的全部快正交质量。特别地
\[
 \eta_\beta/\kappa\ge c\beta^{1/12} L^{-3/2}
                  \gg\beta^{1/24},\qquad
 \delta_\beta/\kappa\to0 .
 \tag{16}
\]

逆向，把任意固定有限维共轭不变紧支光滑函数族按 (10) 送到单位井。选 \(c_0<1/4\)，使整个试向量在 \(\chi_{\mathbf1}=1\) 区域。对每个 \(a\) 取其平移，乘 \(\chi(a)/\sqrt{|\mathcal Z|}\) 后求和，记为 \({\cal I}_\chi\varphi\)。不同井支撑不交，跨井矩阵元由 (S18)–(S20) 至多为 \(C^V\exp(-c\beta V/L^2)\|\varphi\|^2=o(\kappa\Lambda)\|\varphi\|^2\)。故对每个 \(\chi\)
\[
 \begin{split}
 \|{\cal I}_\chi\varphi\|^2
      &=(1+o(\kappa))\|\varphi\|^2,\qquad
       {\cal J}{\cal I}_\chi\varphi=\varphi+o(\kappa)\|\varphi\|,\\
 \langle{\cal I}_\chi\varphi,
      (I-T_\beta/\Lambda){\cal I}_\chi\varphi\rangle
      &=\kappa\left[\tfrac12\|\nabla\varphi\|^2+
         \int Q|\varphi|^2+o(1)\|\varphi\|^2\right],\\
 Q(x)&=\tfrac12\sum_{i<j}|[x_i,x_j]|^2 .
 \end{split} \tag{17}
\]
这里慢型收敛见 [LIMIT (9)–(11)](../small-valley71/LIMIT.md)，也可直接对紧支函数用交换子展开和 Fourier 收敛。(15) 与 (17) 一起给出各等型的上、下比较。若在规约前去掉全部中心扭转，将漏掉非平凡等型的多重性。
