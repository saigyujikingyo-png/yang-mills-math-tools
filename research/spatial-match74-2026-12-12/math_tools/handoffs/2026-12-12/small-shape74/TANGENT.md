# 常值非交换背景下的磁 Hessian

本轮仅化简 [第 73 轮 ANGULAR (1132)–(1137)](../small-shape73/ANGULAR.md) 的有限格四次系数。三维空间周期 \(L_i\ge4,\ L=\max_i L_i,\ V=\prod_i L_i\)。固定紧连通李群，李代数 \(\mathfrak g\) 非阿贝尔简单，固定忠实酉表示 \(\rho\)，不要求不可约。用
\(\langle H,J\rangle=\operatorname{ReTr}(H^*J)/\dim_{\mathbb C}\rho\)
给出李代数内积，\(d=\dim\mathfrak g\)。取正交基 \(T_a\)，令
\[
 \begin{gathered}
  C=C_{\rm Ad},\qquad
   -\operatorname{tr}_{\mathfrak g}(\operatorname{ad} X)^2=C|X|^2,\qquad
   \mathscr C_\rho=-\sum_a T_a^2,\qquad
   R_\rho=\frac{\operatorname{ReTr}(\mathscr C_\rho^2)}
                         {d\dim_{\mathbb C}\rho}=\frac{t_\rho}{d},\\
   q_i=t x_i,\qquad a_i=\operatorname{ad}x_i,\qquad
   F_{ij}=[x_i,x_j],\qquad f_{ij}=|F_{ij}|^2,\qquad
   G_i=\sum_j[x_j,[x_i,x_j]],\qquad \langle x_i,G_i\rangle=\sum_j f_{ij}.
 \end{gathered}                                                     \tag{1143}
\]
迹 \(\operatorname{Tr}\) 用于表示空间或全块，\(\operatorname{tr}\) 用于单个伴随颜色块。不除颜色维数。这里 \(G_i=\nabla_i Q(x)\)，\(Q=\sum_{i<j}f_{ij}/2\)。始终在普通非零动量 \(p\) 处取展开。用
\[
 \ell_i=2-2\cos p_i,\quad c_i=\cos p_i,\quad s_i=\sin p_i,\quad
 u=\sum_i\ell_i,\quad g=\omega'(u)=[u(u+4)]^{-1/2}
\]
表示三角函数和频率导数。\(g',g'',g'''\) 都对 \(u\) 求导。下文 \(O(t^m)\) 为固定 \(p\ne0\) 的系数余项，所有所需低次系数均为精确 Taylor 系数。

## 1　乘法扰动及增广磁算子

用 \(U_{s,i}=e^{B_{s,i}}e^{q_i}\) 作边的**左乘**扰动，记 \(H_B\) 为原空间磁价 \(S\) 对 \(B\) 的 Hessian 在 \(B=0\) 的 Fourier 块，\(G_i(t)\) 为在任一位置的边导数。一次变化只读恒定部分，因为背景平移不变。由常值磁价在恒定对数中的首项 \(t^4 Q\)，左乘和加性坐标的一阶微分在零背景一致，有
\[
 \begin{gathered}
 G_i(t)=t^3G_i+O(t^4),\qquad
 P_i=e^{{\rm i}p_i} e^{t a_i},\quad A_i=I-P_i,\quad A=(A_i)_i,\qquad
 \Delta=A^* A=\sum_i(2-P_i-P_i^*),\\
 \mathsf T=H_B+AA^*=\Delta^{\oplus3}+\mathsf B .
 \end{gathered}                                                     \tag{1144}
\]
相关符号均在实 \(t\) 处使用，\(A\) 是零均值规方向在该动量的列。左乘 Hessian 服从精确关系
\[
   H_B A=\mathcal R,\qquad
      \mathcal R_i=-\tfrac12\operatorname{ad}G_i(t)(I+P_i).          \tag{1145}
\]
在位置表中，规变 \(\phi\) 对 \(B_{s,i}\) 的切向是
\[
    \phi_s-\operatorname{Ad}(e^{q_i})\phi_{s+i}
       -\tfrac12[B_{s,i},\phi_s+\operatorname{Ad}(e^{q_i})\phi_{s+i}]
       +O(|B_{s,i}|^2\|\phi\|).
\]
从 \(\log(e^{\epsilon\phi_s}e^{B_{s,i}}
 e^{-\epsilon\operatorname{Ad}(e^{q_i})\phi_{s+i}})\) 求导即得。在规不变的一次导数等式中再对 \(B\) 求导，用不变内积和 Fourier 变换得到 (1145)。特别，非平坦场下 \(\mathcal R\) 不能删去。

对 \(i\ne j\)，定义表示空间中的面及其对数
\[
 Z_{ij}(t)=e^{t x_i}e^{t x_j}e^{-t x_i}e^{-t x_j},\qquad
 H_{ij}(t)=\log Z_{ij}(t),\qquad J_{ij}=\operatorname{ad} H_{ij}(t).
\]
写 \(J^0_{ij}=[a_i,a_j]\)。常值群交换子的前三次给
\[
   J_{ij}=t^2J^0_{ij}+\tfrac12t^3[a_i+a_j,J^0_{ij}]+O(t^4).
\]
记 \(D_{ij}(t)\) 为单面弦价 \(1-\operatorname{ReTr}(e^w Z_{ij})/\dim_{\mathbb C}\rho\) 在 \(w=0\) 的 Hessian。则
\[
 \begin{split}
 D_{ij}(t)&=I+t^4 D^0_{ij}+O(t^5),\\
 \langle w,D^0_{ij}w\rangle&=
       -\operatorname{ReTr}(w^2 F_{ij}^{\,2})/(2\dim_{\mathbb C}\rho),
       \qquad
 \operatorname{tr}D^0_{ij}=-R_\rho f_{ij}/2 .
 \end{split}                                                       \tag{1146}
\]
确实 \(w^2\) 为 Hermitian，仅 \(Z_{ij}\) 的 Hermitian 部分进入，后者为 \(I+t^4 F_{ij}^2/2+O(t^5)\)。求迹用
\[
   -\frac{\operatorname{ReTr}(\mathscr C_\rho X^2)}
                      {\dim_{\mathbb C}\rho}=R_\rho |X|^2 .
\]
因为左侧为不变二次型，由简单性成比例，再对 \(X=T_a\) 求和即得。没有把 \(\mathscr C_\rho\) 假定为表示空间上的标量。

## 2　从四根有序边直接读块

令 \(U_{ij}=\operatorname{Ad}Z_{ij}=e^{J_{ij}}\)。一张 \((i,j)\) 面按正向读，四根边的左乘扰动移至背景面左边时，依次得到
\[
    B_i,\qquad P_i B_j,\qquad -U_{ij}P_j B_i,\qquad -U_{ij} B_j .
                                                                    \tag{1147}
\]
这里写的是各线性插入的 Fourier 符号。实际先对实扰动求二阶型，再复化为 Hermitian 矩阵。把 (1147) 的四项写成 \(b_1,\ldots,b_4\)。单面二次微分是
\[
 \left\langle\sum b_a,D_{ij}\sum b_a\right\rangle
       +\sum_{a<b}\langle S'_{ij},[b_a,b_b]\rangle ,
\]
其中 \(S'_{ij}\) 是 (1146) 那一面价的一次微分，\(S'_{ij}=H_{ij}+O(t^6)\)，由 \((Z_{ij}-Z_{ij}^{-1})/2\) 的李代数投影得到。因此先后两个不同插入间的有序块为
\(E=D_{ij}-J_{ij}/2+O(t^6)\)，并有 \(E U_{ij}=E^*+O(t^6)\)。这里的 \(O(t^6)\) 用 \(J_{ij}=O(t^2)\) 和 \(D_{ij}-I=O(t^4)\)。

每张面按 \(j\) 向对 \(ii\) 块的贡献为
\[
 D_{ij}+P_j^* U_{ij}^*D_{ij} U_{ij}P_j
                       -E U_{ij}P_j-P_j^*U_{ij}^* E^* .
\]
把 \(i,j\) 互换，面方向反转且 \(J_{ji}=-J_{ij}\)，可得到 \(jj\) 块。加 \(A_iA_i^*\) 后扣掉 \(\Delta\)，得到余下的对角。对 \(ij\) 块，按 (1147) 的次序直接为
\[
 E P_i-E U_{ij}-P_j^*U_{ij}^* E^* P_i+
                  P_j^*U_{ij}^* E U_{ij}+A_iA_j^* .
\]
用 \(P_iP_j=U_{ij}P_jP_i\)，有
\(P_iP_j^*-P_j^*P_i=-P_j^*(U_{ij}-I)P_jP_iP_j^*\)。
合并这些式子给
\[
 \boxed{\begin{split}
 \mathsf B_{ii}
     &=\sum_{j\ne i}\left[
        \tfrac12(P_j^*J_{ij}-J_{ij}P_j)
                    +t^4\ell_j D^0_{ij}\right]+O(t^5),\\
 \mathsf B_{ij}
     &=-\tfrac12 t^2(1+e^{-{\rm i}p_j})(1+e^{{\rm i}p_i})J^0_{ij}
                            +O(t^3)\qquad(i\ne j).
 \end{split}}                                                       \tag{1148}
\]
特别 \(\mathsf B=O(t^2)\)。非对角到二次就够，因为迹中它至少出现两次。

## 3　增广块相对标量频率的四次迹

以横线表示对三个动量分量的独立反号平均。即使 \(p_i=0,\pi\) 也按重复权平均。对所有固定有限周期，求和时可先作这份平均。令
\[
  Z_{ij}^{\rm curv}
    =-\frac g4\big[R_\rho(\ell_i+\ell_j)+C(c_i+c_j)\big]
       +C g'\left[-\frac{s_i^2+s_j^2}4+
                           \frac{(4-\ell_i)(4-\ell_j)}8\right].
\]
则
\[
  [t^4]\ \overline{\left(\tfrac12\operatorname{Tr}\omega(\mathsf T)
           -\tfrac32\operatorname{tr}\omega(\Delta)\right)}
        =\sum_{i<j}Z_{ij}^{\rm curv} f_{ij}.                        \tag{1149}
\]
先写 \(\Delta=uI+t\Delta_1+t^2\Delta_2+\cdots\)，其中
\(\Delta_1=-2{\rm i}\sum_i s_i a_i,\ \Delta_2=-\sum_i c_i a_i^2\)。
因 \(\mathsf B=O(t^2)\)，左侧只读
\[
    \tfrac12\sum_i\operatorname{tr}(\omega'(\Delta)\mathsf B_{ii})
                    +\tfrac14 g'\operatorname{Tr}\mathsf B^2
\]
的四次项，误差至少五次。第一项用迹导数，第二项已可在 \(uI\) 处读。对有序对 \(i,j\)，(1148) 中相应对角的二次与三次系数为
\[
    -{\rm i}s_j J^0_{ij},\qquad
    -\tfrac{{\rm i}}2 s_j [a_i,J^0_{ij}]
                           -\tfrac12 c_j\{a_j,J^0_{ij}\}.
\]
四次系数的迹为 \(-(R_\rho\ell_j+C c_j)f_{ij}/2\)，由 (1146) 和
\(\operatorname{tr} a_j[a_i+a_j,J^0_{ij}]=C f_{ij}\) 得到。实反对称矩阵与实对称矩阵的乘积迹为零，故 \(\Delta_2,\Delta_1^2\) 乘二次块均不贡献。三次块左乘 \(\Delta_1\) 并反射平均，迹为 \(-C s_j^2 f_{ij}\)。最后由 (1148)，
\[
 [t^4]\overline{\operatorname{Tr}\mathsf B^2}
     =C\sum_{i<j}\left[s_i^2+s_j^2+
                           \tfrac12(4-\ell_i)(4-\ell_j)\right] f_{ij}.
\]
逐对相加得到 (1149)。[SLICE](SLICE.md) 接着扣纵向并恢复原固定加性横切。
