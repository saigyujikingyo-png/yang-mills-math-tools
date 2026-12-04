# 四面局部扣除与一根边上的响应

固定四维纯 SU(2) 普通各向同性 Wilson，耦合 \(\beta>0\)。空间为各向偶周期至少四的环面，先取时间真空，也可取其三个空间周期都发散的局域极限。\(P\) 是真空归一时间正转移。用[整片 Markov 性](../corner-team/seed19-sources.md)和[局部正密度](../return-current/LABELS.md)。以下导数一律在时零空间边上，单位三球的度量。切向量内积和范数含原概率平均。半迹为 \(B_p\)。旧表 \(\mathcal L\) 含常数和三种取向、所有位置的基本面半迹的闭线性包。

## 1　只要对四列作投影

给一根边 e，记其四张空间邻面为 \(p\sim e\)，写
\[
 B_p=u_e\cdot b_{ep},\qquad t_{ep}=\nabla_e B_p=\Pi_{u_e} b_{ep},\quad
 \Pi_u=I-uu^\top,\qquad T_e c=\sum_{p\sim e}c_p t_{ep}.
\]
给定其余边，u 的密度正比于 \(e^{u\cdot H}\)，H 含四根磁钉和两根电钉的和乘 \(\beta\)，\(|H|\le6\beta\)。任取依赖中央片有限条边的协变多项式切场 a，定义
\[
 K_e=T_e^*T_e,\qquad a^\circ=a-T_e K_e^{-1}T_e^*a,\qquad
 S_e(a)=-\operatorname{div}_e a-a\cdot H .
\]
投影用真实均值，系数是数，不随单个构形变化。逐构形投影到四个向量的补空间通常会抹掉全部三维切向。分部积分给
\[
 E[S_e(a)\mid\text{除 e 外全部时空链接}]=0,\qquad
 \langle S_e(a),f(X_0)\rangle=\langle a,\nabla_e f\rangle .
\]
故 \(S_e(a^\circ)\) 与旧表全部正交。离开 e 的任意单一旧面不用计算。更强的是它与**不读 e 的所有原场函数**正交，含正负两侧时间片。触及 e 的单面这里只扣半迹的线性表。

设 \(H=\beta(H_0+h_-+h_+)\)，\(H_0\) 是四根空间钉，相邻片的同边经真实时间键运回。令 \(S_e^-(a)=-\operatorname{div}_e a-\beta a\cdot(H_0+2h_-)\)。对每个 \(j\ge1\)，整片反射及条件独立给
\[
 \boxed{ \langle S_e(a^\circ),P^j v\rangle
            =E[\overline{S_e^-(a^\circ)}\,v(X_j)] . }                 \tag{1}
\]
右端只用单份原场。完整平方成本仍取 S，不能仅将 \(S^-\) 的读数与别的臂无条件相乘。若 a 本身读过去，(1) 的加倍不再自动成立。

## 2　四列的条件数

每张面离 e 最远的平行边分别从 e 沿两条横轴移动 \(\pm1\) 格。四根边互异且两两不共面，最小偶周期四亦然。给定其余全部原场，它们独立，四个 \(b_{ep}\) 各为对应边的正交像。球面指数倾斜强度 \(r\le6\beta\) 时，每个垂直于外场方向的坐标二矩
\(b(r)=I_2(r)/(r I_1(r))\ge1/(4+r)\)。由 Bessel 级数或分部积分得
\(b(r)=1/(4+r I_3(r)/I_2(r))\)，末比小于一，因为它是六维球面倾斜后的轴向均值。r=0 取极限。外场正交补与 \(u_e^\perp\) 至少共有两个方向。因此
\[
 \boxed{\quad \frac2{4+6\beta}I_4\preceq K_e\preceq
   k_+ I_4,\qquad k_+=\min(4,12/\beta).\quad}                         \tag{2}
\]
上端用迹和 \(E(1-B_p^2)\le2E(1-B_p)\le3/\beta\)，见[原单面证明](../face-polynomial/WILSON.md)。若只知有限边 DLR 而未给单面均值，保留上端 4。四列条件数在有该均值时至多 44，因为在 \(\beta=3\) 两式相交。

## 3　全空间旧 Gram 也有多项式下端

固定其余场令 \(l=u\cdot d\)，\(d\) 可随其余场变化。\(S_e(\nabla l)=3l-d\cdot H+l(u\cdot H)\)。条件下以自身为测试函数，再用 \(E[l\,S_e(\nabla l)]=E|\nabla l|^2\)，得到
\[
 E|S_e(\nabla l)|^2
   = E[(2+u\cdot H)|\nabla l|^2+3|l|^2]
   \le (3+12\beta)E|\nabla l|^2 .                                     \tag{3}
\]
最后一步先用 \( |l|^2=|d|^2-|\nabla l|^2 \)，再用 \(E|\Pi_u d|^2\ge3|d|^2/(4+6\beta)\)。确实球面二矩的轴向特征值为 \(1-3b(r)\)，横向为 \(b(r)\le1/4\)。故条件 Cauchy 给 \(\operatorname{Var}_e(l)\ge E_e|\nabla l|^2/(3+12\beta)\)。向量值逐坐标求和，复值分实虚。

空间边按方向及横坐标之和奇偶分六色，同色边互不共面。任一 \(h=\sum_p c_pB_p\) 给定一色之外全场，是独立一次式的和。对六色条件方差求和，一张面被其四条边各计一次。由 (2)、(3) 得
\[
 \boxed{\quad \operatorname{Var}(h)\ge
 \langle h,(1-P^2)h\rangle\ge
 \frac{8}{6(4+6\beta)(3+12\beta)}\sum_p |c_p|^2 .\quad}               \tag{4}
\]
第二项为给定前一整片的剩余方差，比再给定一色外所有信息大。旧表平移 Gram 及其一步平方损失可直接用这个下端。[上轮式 (5)](../momentum-rank/BOX.md)中的 g 因而可以替换，完全避免指数小球费用。这里的六色只是比较式里的除数，不能无系数相加。

## 4　不同边对同一面的拟合不能任意分歧

设 f 为光滑中央波。取 \(a_e=K_e^{-1}T_e^*\nabla_e f,\ R_e=\nabla_e f-T_e a_e\)。对同面两条不同边 e、l，二者共用的基本面恰为 p。令 \(M=\nabla_l\nabla_e B_p\)。四元数乘法使混合矩阵在环境空间是正交阵的两侧切投影，故 \(|M|_{\rm HS}^2=2+B_p^2\ge2\)。混合导数交换给
\[
 (a_{ep}-a_{lp})M=\nabla_e R_l-\nabla_l R_e.
\]
与 M 配对，把两个导数移回。M 的每个对应分量在求导变量上都是一次式的梯度，(3) 分别适用。因此
\[
 |a_{ep}-a_{lp}|^2\le(3+12\beta)(\|R_e\|^2+\|R_l\|^2).
\]
记 \(\bar a_p=\tfrac14\sum_{e\in p}a_{ep}\)。四点方差恒等式与每边四面给
\[
 \begin{split}
 \sum_e\|R_e\|^2
 &\le\inf_{b}\sum_e\|\nabla_e f-\sum_{p\sim e}b_p t_{ep}\|^2\\
 &\le\sum_e\|\nabla_e f-\sum_{p\sim e}\bar a_p t_{ep}\|^2\\
 &\le[1+3k_+(3+12\beta)]\sum_e\|R_e\|^2
 \le 469\sum_e\|R_e\|^2 .                                            \tag{5}
 \end{split}
\]
上端用逐边正交、(2)，在 \(\beta=3\) 取共同粗上端。无限格允许右端为无穷；若要求 b 平方可和，另用下一节的系数控制。此式比较的是梯度平方，未把它当成时间损失，也没有把所有边的检测值直接相加支付时间预算。
