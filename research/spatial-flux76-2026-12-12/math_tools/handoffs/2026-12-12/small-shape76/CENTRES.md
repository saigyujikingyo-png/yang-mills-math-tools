# 中心陪集、角色和三轴的选择

设 \(\widetilde G\) 为单连通紧单群，\(G=\widetilde G/\Gamma\)，给定共同李代数内积。\(\widetilde Z=Z(\widetilde G)\)。记 \(P^\vee,Q^\vee\) 为余权格、余根格。以 \(v\mapsto\exp(2\pi v)\) 取约定，
\[
 \widetilde Z=P^\vee/Q^\vee,\qquad
 Z(G)=\widetilde Z/\Gamma,\qquad
 \widehat{Z(G)}=\{\tilde\chi\in\widehat{\widetilde Z}:
                                      \tilde\chi|_\Gamma=1\}.
                                                                    \tag{1254}
\]
第二式也可直接看出，因为商中中心的任一提升与整个覆盖群的交换子都在离散核中，由连通性只能恒为单位。一次选定商群后，中心值和特征标都必须在商上取。下文采用 [Etingof 讲义 Corollary 43.5](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf#page=231) 的中心与商群约定，在对偶根系上运用 [同讲义 Proposition 30.16](https://ocw.mit.edu/courses/18-755-lie-groups-and-lie-algebras-ii-spring-2024/mit18_755_s24_lec_full.pdf#page=163) 的极小余权分类。以下整数均可由 [roots.py](roots.py) 从 Cartan 矩阵的反射直接复核。

## 1　单连通表与最短根数

按 [GEODESIC (1251)](GEODESIC.md)，给定 \(\widetilde z\) 只需一份闭正室内满足所有根值为 \(0,\pm1\) 的余权。非零者为最高根系数是 1 的节点所对应的基本余权。其根数等于全部根数减去删去该节点后子根系的根数，因为正根在简单根基中系数均非负。下表指数 \(v\) 已除以 \(2\pi\)，\(e_i\) 取标准的根坐标，\(\omega_j^\vee\) 为基本余权，编号按 [Atlas 的 Bourbaki 图](https://www.liegroups.org/demos/root-systems/)。

| 类型 | \(\widetilde Z\) | 非零余权 \(v\) 或中心记号 | \(N_{\widetilde G}\) |
|---|---|---|---|
| \(A_{l-1},\ l\ge2\) | \(\mathbb Z_l\) | \(k,\ v=\sum_{j\le k}e_j-(k/l)\sum_{j=1}^l e_j,\ 1\le k<l\) | \(2k(l-k)\) |
| \(B_l,\ l\ge2\) | \(\mathbb Z_2\) | \(e_1\) | \(4l-2\) |
| \(C_l,\ l\ge2\) | \(\mathbb Z_2\) | \(\tfrac12\sum e_j\) | \(l(l+1)\) |
| \(D_l,\ l\ge4\) | 奇 \(l\) 为 \(\mathbb Z_4\)，偶 \(l\) 为 \(\mathbb Z_2^2\) | \(v=e_1\) | \(4(l-1)\) |
| \(D_l,\ l\ge4\) | 同上 | \(s_\pm=\tfrac12(e_1+\cdots+e_{l-1}\pm e_l)\) | \(l(l-1)\) |
| \(E_6\) | \(\mathbb Z_3\) | \(\omega_1^\vee,\omega_6^\vee\) | \(32\) |
| \(E_7\) | \(\mathbb Z_2\) | \(\omega_7^\vee\) | \(54\) |
| \(E_8,F_4,G_2\) | 平凡 | 无 | 无 |

在 \(A_{l-1}\) 中上述生成元对应标量 \(e^{-2\pi{\rm i}/l}\)；改用其逆元不改变代价。\(B_l\) 的根为 \(\pm e_i\pm e_j,\ \pm e_i\)，\(C_l\) 的末类为 \(\pm2e_i\)，直接代入便给两行计数。\(D_l\) 只有 \(\pm e_i\pm e_j\)，余根格为偶和整数向量。\(v\) 是 \(\operatorname{Spin}(2l)\to SO(2l)\) 的非平凡核元。奇 \(l\) 时 \(s_+\) 是生成元，\(2s_+=v,\ s_-=-s_+\)。偶 \(l\) 时 \(s_++s_-=v\)，三个元均为二阶。\(E_6\) 两种删点都得 \(D_5\)，故 \(72-40=32\)。\(E_7\) 删末点得 \(E_6\)，故 \(126-72=54\)。

## 2　商和单轴角色

置 \(\mu_G(1)=+\infty\)，对非平凡特征标定义
\[
 N_G(z)=\min_{\tilde z\mapsto z}N_{\widetilde G}(\tilde z),\qquad
 \mu_G(\chi)=\min_{\chi(z)\ne1}N_G(z)
            =\min_{\tilde\chi(\tilde z)\ne1}
                                      N_{\widetilde G}(\tilde z).
                                                                    \tag{1255}
\]
第一式因取所有提升中的最短对数，第二式因被角色区分的中心元是整陪集。故可先在覆盖上算检测费用，再按 (1254) 删掉不允许的角色。不能先把所有角色的最慢者取出再对群作商。

**\(A_{l-1}\) 的任意商。** 令 \(q=l/|\Gamma|\)，剩余中心为 \(\mathbb Z_q\)。代表 \(k\bmod q\) 的全部提升为 \(k+tq\bmod l\)。令 \(r=\min_{t\in\mathbb Z}|k+tq|\)，则
\[
     N_G(k)=2r(l-r),\qquad
          \mu_G(\chi)=2(l-1)\quad(\chi\ne1).
                                                                    \tag{1256}
\]
第一式由 \(2k(l-k)\) 在 \([0,l/2]\) 上递增及反射得到。第二式因每个非平凡角色都能检测生成元。若 \(q=1\) 就没有非平凡角色。在 \(q\) 为偶数且 \(k=q/2\) 时，正负两份提升可同样最短，若 \(\Gamma=1\) 它们是同一元素。

**\(D_l\) 的全部情形。** 记
\(b_v=4(l-1),\ b_s=l(l-1)\)，有 \(b_v\le b_s\)，等号只在 \(l=4\)。任一允许的非平凡角色的费用是
\[
 \mu_G(\chi)=
   \begin{cases}
       b_v,&\tilde\chi(v)\ne1,\\
       b_s,&\tilde\chi(v)=1 .
   \end{cases}                                                       \tag{1257}
\]

| \(\Gamma\) | 剩余中心 | 允许的非平凡角色 |
|---|---|---|
| 平凡，\(l\) 奇 | \(\mathbb Z_4\) | 按 \(s_+\) 编号，\(1,3\) 取 \(b_v\)，\(2\) 取 \(b_s\) |
| 平凡，\(l\) 偶 | \(\mathbb Z_2^2\) | 核为 \(\langle s_\pm\rangle\) 的两个取 \(b_v\)，核为 \(\langle v\rangle\) 的一个取 \(b_s\) |
| \(\langle v\rangle\) | \(\mathbb Z_2\) | 唯一非平凡者取 \(b_s\)，两份自旋提升同价 |
| \(\langle s_+\rangle\) 或 \(\langle s_-\rangle\)，\(l\) 偶 | \(\mathbb Z_2\) | 唯一非平凡者取 \(b_v\)，向量和另一自旋同陪集 |
| \(\widetilde Z\) | 平凡 | 无 |

在最后一个非平凡商的情形，若 \(l>4\)，最短提升只能是 \(v\)。例如 \(\operatorname{Spin}(12)\) 两档为 \(20,30\)，商掉 \(v\) 后只剩 \(30\)，商掉一个自旋元后只剩 \(20\)。\(D_4\) 三份根数全为 \(12\)，与三重对称相符。

**其他各族。** \(B_l,C_l,E_6,E_7\) 的中心为素数阶，单连通时全部非平凡角色取表内唯一的根数，非平凡商中心平凡。\(E_8,F_4,G_2\) 自始没有中心角色分裂。

## 3　全谱最低的中心间隙

若 \(Z(G)\ne1\)，令
\(\mu_*=\max_{\chi\ne1}\mu_G(\chi)\)，这里取单轴角色。由 [GEODESIC (1252)–(1253)](GEODESIC.md) 得
\[
 \boxed{\quad
 S_{\chi,L}=\frac1{\sqrt C}
               \min_i W_i\,\mu_G(\chi_i),\qquad
 \max_{\chi\ne1}S_{\chi,L}
      =\frac{\mu_*}{\sqrt C}\max_i W_i .
 \quad}                                                            \tag{1258}
\]
左式在角色三元组上取值，右式的上端由只激活一个最佳轴和一个最佳角色取得。由 [SHAPE (1227)](SHAPE.md)，最大 \(W_i\) 恰在最短轴上。达到第二式的角色可任选最短轴的非空子集，在每条选中轴取任一单轴最大费用角色，其他轴取平凡；这也列尽全部达到最大者。

(1258) 结合 [COUNT (1249)](COUNT.md) 给真实全谱首隙的主指数。它选择的是最慢的**指数尺度**。若不同角色主指数相等，或随盒形变化相对差趋零，尚须更细的余项判断真实先后。
