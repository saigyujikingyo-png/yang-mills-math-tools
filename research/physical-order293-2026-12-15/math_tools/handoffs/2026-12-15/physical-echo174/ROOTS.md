# 哪些实际物理根能够承担换号

2026-12-17，EC57–61。使用[EC17–25](PROPAGATION.md)，考察归一工作圆上的真实零空间动量根，重数逐个计入。写
\(W_t e_i=e^{t\lambda_i} e_i\)，\(\|e_i\|=1\)。
\(\lambda_i\) 是 B1 的公共平移后指数。若首根归零的原能量为 \(E_i\)，则 \(\lambda_i=c-16u_n E_i\)。以下偏离零均指这个平移后的指数。真空根也须计入。

## 1　先从支撑上剔除根

对 \(0<h\le1/2,\ R\ge1\) 和任意 \(J\subset J_0\)，令
\[
 \begin{split}
 L(h)&=\sum_{\mathbf m_i=0,\ |\lambda_i|<h}\lambda_i^2,\\
 M(J;h,R)&=\sum_{\substack{\mathbf m_i=0,\ -R\le\lambda_i\\|\lambda_i|\ge h}}
       (e^{\lambda_i/2}-1)^2\sum_{j\in J}|\langle e_i,f_j\rangle|^2 .
 \end{split}
\]
按 [EC46](BITS.md) 的注记，精细原格上的 \(J_0\) 都有主向量。记 \(\sigma_0>0\) 为 \(\sigma\) 在充分细格上的共同下端。则
\[
 \boxed{\quad
 {\cal V}(J)\le C L(h)+M(J;h,R)+C e^{-\sigma_0 R}.
 \quad}
 \tag{EC57}
\]
用 \(v_j\le\|(W_{1/2}-1)f_j\|^2\) 展开，零根方向 \(W_t=0\) 与 \(f_j\) 正交。EC9 给
\(\sum_j|\langle e_i,f_j\rangle|^2\le C e^{2\sigma\lambda_i}\)。
对 \(\lambda_i<-R\) 提出 \(e^{-\sigma_0 R}\)，余和
\(\sum_i e^{\sigma\lambda_i}(e^{\lambda_i/2}-1)^2\le C\)
由 EC2 的三时二差得到。对 \(|\lambda_i|<h\) 用 \(|e^{\lambda_i/2}-1|\le C|\lambda_i|\)。

例如令 \(h=\ell^{-1},\ R=\max(1,\sigma_0^{-1}\log\ell)\)。若零动量中 \(\sum_{|\lambda_i|<h}|\lambda_i|\le C\)，而补集质量至多 \(1/8\) 的某一批 \(J\) 有 \(M(J;h,R)\le C/\ell\)，便有 \(m_A\ge cXL^2\ell^2\)。这里只是对同一物理热谱分段，没有缩小胞几何。前件尚待物理验证。

## 2　若辅助下端达到，物理侧的二分

假设沿某列 \(m_A\le C_0 XL^2\ell\)。[EC25](PROPAGATION.md) 给出至少 \(aX\) 个号的集合 \(S\)，其上 \(v_j\ge a/X\)，其中 \(a>0\) 固定。可兼取 [EC34](ECHO.md)、[EC51](BITS.md) 后的同一批。取固定 \(R\) 足够大，使 EC57 尾项至多 \(a^2/16\)。存在固定 \(c_0>0\)，使每个固定 \(0<h<1/2\) 下都有以下至少一项成立。

* 小指数的二阶和 \(L(h)\ge c_0\)。
* 在 \(\mathbf m_i=0,\ -R\le\lambda_i,\ |\lambda_i|\ge h\) 中有一条单位物理本征向量 \(e_i\)，满足
\[
   c_h/\sqrt X \ \le\ |\langle e_i,f_j\rangle|
                \ \le\ C_h/\sqrt X
         \quad\text{对至少 }c_h X\text{ 个 } j\in S.
 \tag{EC58}
\]

证明第二项时，若第一项失败，取 \(c_0\) 使小指数费用也至多 \(a^2/16\)。排去这两项逐号合计超过 \(a/(2X)\) 的号，至多损失 \(aX/4\) 个。剩余号每个的中段费用至少 \(a/(2X)\)。中段根数
\[
 N_{h,R}\le C_R/h^2
 \tag{EC59}
\]
由 \(\sum_{\lambda_i\ge-R}\lambda_i^2\le C_R\) 即得，此式再由 EC2 的固定正时二差可证。每号至少一根贡献 \(a/(2N_{h,R}X)\)，同一根至少服务 \(c_h X\) 个号。系数上端由 EC9 对该根的平方和给出，取 \(C_h\) 够大再删一半即可。重根时对任意预选的正交本征基都能找到这样的成员，未将任意一个指定的基向量当成唯一见证。

## 3　若固定偏移的物理向量均只覆盖少数号

若每个固定 \(h>0\) 上 EC58 都沿该列最终失败，则可取 \(h_k\downarrow0\) 和物理子列，使 \(L(h_k)\ge c_0\)。于是
\[
       \sum_{\mathbf m_i=0,\ |\lambda_i|<h_k}|\lambda_i|
                            \ge c_0/h_k .
 \tag{EC60}
\]
由 B1 和 [#107 (3)](../../2026-12-14/physical-mark107/README.md)，
\(\sum_{\mathbf m_i=0,\ \lambda_i\ge-1}\lambda_i=O(1)\)，
因为从 B1 中去掉的非零动量、\(\lambda_i\ge-1\) 的根只有有界个。故正负两边在 \(\lambda_i\ge-1\) 上的绝对和分别至少 \(c/h_k\)。再用共同平方和上端及 Cauchy，对任意固定 \(0<b<1\) 都有
\[
 \#\{\mathbf m_i=0,\ 0<\lambda_i<b\}\ge c'/h_k^2,\qquad
 \#\{\mathbf m_i=0,\ -b<\lambda_i<0\}\ge c'/h_k^2
 \tag{EC61}
\]
于充分晚子列上成立。因为 \(|\lambda_i|\ge b,\lambda_i\ge-1\) 的那部分对各自一阶和至多贡献 \(O_b(1)\)。这没有断言在宽度 \(h_k\) 本身两边都达到这个数目。

所以如果零动量的有界能窗上一阶绝对和一致有界，且每个固定偏移窗的本征向量都不满足 EC58，就有 \(m_A/(XL^2\ell)\to\infty\)。[两种有限正传递](CONTROLS.md) 分别演示一条普遍重叠的根和许多小偏移根。这里尚未排除两者。
