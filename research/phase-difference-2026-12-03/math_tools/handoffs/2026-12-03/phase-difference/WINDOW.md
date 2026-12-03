# 一段固定的非接触时间窗能读到多少

这是[差矩阵](DIFFERENCE.md)以外的另一条确定性上端。可选任意固定短时间偏移、任意空间标签。一张表只用同圆的原矩。它的用途是量化有符号相消和截断误差的交换。没有假定真空主导或谱有隙。

令 \(\mathsf C(v)_{ij}=C(v+s_i+s_j)_{ij}\)，\(0\le s_i\le s_*\)。定义反向参考 \(\overline{\mathsf C}(v)\) 为把每个 \(s_i\) 换成 \(s_*-s_i\)。同一位置可以重复作为多个列标签。固定 \(w<\tau,\ t-\tau\ge8h,\ r=(P-t-h-2s_*-\tau)/(2h)\ge4\)。整数 n≥1，格距使 h/n 可取整步。令
\[
 p_n(y)=y^n\sum_{k=0}^n {n+k-1\choose k}(1-y)^k
       =\sum_{k=0}^n b_k y^{n+k},\qquad a_k=1+k/n .
\]
记 \(D_a=\mathsf C(t-ah)-\mathsf C(t+(1-a)h)\)，取
\[
 U_n=\mathsf C(t)-2\sum b_k D_{a_k}
                  +\sum b_k b_l D_{a_k+a_l}.
\]
全部输入除两张参考表外只落在 \([t-4h,t+2s_*]\)。估计的晚矩阵是 \(\mathsf C(t+h)\)。有
\[
 \boxed{
 U_n-\big(16/27\big)^{2n}\mathsf C(\tau)
 \ \preceq\ \mathsf C(t+h)\ \preceq\
 U_n+\left(\frac{4r^r}{(r+1)^{r+1}}\right)^{2n}
                         \overline{\mathsf C}(\tau).}                   \tag{7}
\]
若只求上端，不需要 \(t-\tau\ge8h\)，只需全部较早矩合法分离、r>0。n 固定时，逆向修正按 \(O(P^{-2n})\) 缩小。对 q 判据可直接减 \(q\mathsf C(t)\)。所有矩阵在只空传播的独立旁观系统上不变。

## 证明与误差

令 \(dM=e^{P\omega/2}d\Sigma/2\)，\(D_\pm=\operatorname{diag}(e^{\pm s_i\omega})\)。在原热迹中
\[
 \mathsf C(v)=\int e^{-v\omega}D_-dM D_-+
                       e^{-(P-v)\omega}D_+dM D_+ .
\]
在 \(U_n-\mathsf C(t+h)\) 中，第一项带
\((1-e^{-h\omega})e^{-t\omega}|1-p_n(e^{h\omega/n})|^2\)，第二项带
\(-(1-e^{-h\omega})e^{-(P-t-h)\omega}|1-p_n(e^{-h\omega/n})|^2\)。
这解释了逆向误差的符号。每项只作同一个对角合同变换，故所有时间和空间交叉同时成立。

在 \(y\ge1\)，用 \(y^{-n}\) 在 1 的 Taylor 余项，
\[
 |1-p_n(y)|\le {2n\choose n+1}y^n(y-1)^{n+1}.
\]
乘 \(y^{-4n}\) 后，上端不超过
\(4^n[(y-1)/y^3]^{n-1}(y-1)^2/y^3\le(16/27)^n\)，因为两个括号因子的最大值都是 4/27。平方后由 \(\mathsf C(\tau)\) 的正向部分支付。

在 \(0\le y\le1\)，\(p_n(y)\) 是 2n 次成功概率 y 的独立试验中至少 n 次成功的概率。按第 n 次成功前的失败数求和即得。故
\(
 0\le1-p_n(y)\le4^n(1-y)^{n+1}.
\)
乘 \(y^{nr}\) 再取最大，得 (7) 右端中的平方根系数。因为 \(D_+=e^{s_*\omega}\operatorname{diag}(e^{-(s_*-s_i)\omega})\)，剩余正矩阵由反向参考的正向部分支付。只在共同守恒扇区用同一双向谱对时成立。

## 能做的和还需付的

\(\sum|b_k|\le2^n\sum_{k=0}^n{n+k-1\choose k}\le8^n\)。若每张输入时间矩都在同一算子范数误差 e 内，\(U_n\) 再加
\((1+4\cdot8^n+2\cdot64^n)e\) 足够，参考矩另付其系数乘 e。若有联合原帧，先按有符号组合再估误差通常更好。n=1 的权是 \(2,-1\)。n=2 的权是 \(6,-8,3\)。将负权换成绝对值不能保留恒等式。

固定时移先按原格日程实现，必要时在每个固定 n 下先将 h 向下舍到 n 个格步的倍数，随后取原极限。让 n 在极限后增大，或另证联合预算。该式给真实局域输出的上端，却不会自动把它压到 \(q\mathsf C(t)\) 以下。无隙模型也满足 (7)。它避免直接测更晚配对，代价是早时数据的精度和列的相关性。
