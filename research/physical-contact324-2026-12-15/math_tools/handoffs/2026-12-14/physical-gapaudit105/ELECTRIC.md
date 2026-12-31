# 连通群每个电通量扇区的低能根

本页只需 [EIGHT (37)](EIGHT.md) 和 [PRODUCTS (34)–(36)](PRODUCTS.md) 的真实正核估计。沿 [R89 HOLONOMY §6](../../2026-12-13/physical-real89/HOLONOMY.md)、[SPLIT §3](../physical-segments105/SPLIT.md) 的物理电扇区提取。若只给普通表，对以下每个固定 \(H\) 的有限格比较可取任意同时提取各扇区的子列。全部扇区用普通真空首能归零。

令 \(G\) 紧连通，\(\mathcal Z=Z(G)^3\)，\(\chi\in\widehat{\mathcal Z}\)。在每个预先固定的正有理空间倍率 \(\mathbf a\) 上，记 \(x_{\chi,j}=uE_{\chi,j}(u\mathbf a)\)，按重数从一开始，缺位取正无穷。令 \(H=\log(1/u)\)。存在 \(b,c,C>0\) 使对充分小的 \(u\) 有

\[
 \begin{split}
     &e^{-C\sqrt H}\le x_{\chi,1}\le e^{-c\sqrt H}
                                      \qquad(\chi\ne1),\\
     &\min(x_{\chi,j},x_{\chi',j})\le b
        \ \Longrightarrow\
               |x_{\chi,j}-x_{\chi',j}|\le e^{-c\sqrt H}.
 \end{split}                                                       \tag{43}
\]
\[
     \sum_{j\ge1}|e^{-r x_{\chi,j}}-e^{-r x_{\chi',j}}|
       \le C H^C\big(r e^{-c\sqrt H}+e^{-b(r-1)}\big)
                                                  \qquad(r\ge1).
                                                                    \tag{44}
\]
在 \(r=t H^{1/3}\) 且 \(t\) 属于正紧集时，(44) 右端至多 \(C' e^{-c' H^{1/3}}\)。这加强了物理多段稿 [SPLIT (29)、(30)](../physical-segments105/SPLIT.md) 的上端。能窗 \(b\) 为固定正数，未给出最优临界值。若另用该稿的矩阵极限，则每个固定编号在各扇区中的能量差都满足 (43)，包括简并情形。

## 1　带群作用的块行

用 [EIGHT](EIGHT.md) 的时间单位 \(u\)，\(k=\lceil\sqrt H\rceil\)，\(S_f=R_f+R_*\)，令 \(\mathcal D\) 是以 \(S_f^k\) 为块的行算子。由于 \(\epsilon^{-1}\sim\sqrt{c_G H}\)，(35)、(36) 给
\[
 \|\mathcal D\mathcal D^*-Q^{2k}\|
   +\|\mathcal D^*\mathcal D-\bigoplus_f S_f^{2k}\|
                                                \le e^{-c_1\sqrt H}.
                                                                    \tag{45}
\]
\(S_f\) 自伴，允许有负谱。各 \(2k\) 次幂正半定。真实切口乘法 \(U_z\) 在每一原片上酉，满足 \(U_z S_f U_z^*=S_{zf}\)，原核与各层读数的相容性见 [R89 HOLONOMY §2](../../2026-12-13/physical-real89/HOLONOMY.md)。在块空间上作用为 \(v_f\mapsto U_z v_{z^{-1}f}\)。则 \(\mathcal D\) 交织这两种表示。以 \(v_f\mapsto U_f^*v_f\) 改坐标后，块空间作用就是正则置换，对角算子变为 \(|\mathcal Z|\) 份 \(S_1^{2k}\)。每个字符中 \(\mathcal D\mathcal D^*\) 和 \(\mathcal D^*\mathcal D\) 的非零谱计重数一致。极小极大原理给
\[
  \sup_{\chi,\chi',j}
   |\lambda_{\chi,j}(Q)^{2k}-\lambda_{\chi',j}(Q)^{2k}|
                                    \le 2 e^{-c_1\sqrt H}.         \tag{46}
\]
这里用算子范数，暂不按每项相加。即使子空间维数不同，补零后仍可用正紧算子的有序列。

## 2　取限及能窗

对固定 \(H\) 取原谱极限。由电缝迹的有限群 Fourier 反演与谱矩，\(\lambda_{\chi,j}(Q)\to e^{-x_{\chi,j}}\)。真空在平凡字符中，故 (46) 与普通下端 [GAP (11)](GAP.md) 给 (43) 第一行。若 \(x=\min(x_{\chi,j},x_{\chi',j})\le b\)，取 \(b<c_1/8\)，则
\[
     e^{-2kx}\ge e^{-2kb},\qquad
     1-e^{-2k|x_{\chi,j}-x_{\chi',j}|}
                             \le 2e^{-c_1\sqrt H+2kb}.
\]
右边最终小于 \(1/2\)。取对数可得 (43) 第二行，尤其另一根也必须存在。此法没有从固定时长的迹 \(o(1)\) 直接抽取指数精度。

在 \(\min(x_{\chi,j},x_{\chi',j})\le b\) 的项上，由 (T1) 得项数至多 \(2e^b H^{C_0}\)，用指数函数的 \(r\)-Lipschitz 界相加。余项用 \(e^{-r x}\le e^{-(r-1)b}e^{-x}\)，再以真热迹估计。得 (44)。

## 3　关于非平凡电缝的另一种读法

若 \(z\ne1\in\mathcal Z\)，对相同 \(r\) 有
\[
   0\le \operatorname{Tr}(U_z e^{-ru\mathcal H})
          \le C H^C\left(r e^{-c\sqrt H}+e^{-b(r-1)}\right).
\]
这是字符和为零与 (44) 的直接结果，非负性由真实扭曲 Wilson 配分给出。对转移时长远大于 \(e^{C\sqrt H}\)，普通下端 (11) 反而使此迹趋向一。两种估计都固定空间，不是共同放大的低温结论。
