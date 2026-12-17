# 按条件密度抽列和行，读取厚带的首根

## 1　所用的根和先验

仍是 [GRAM (28)](GRAM.md) 的两端报告，允许同时覆盖两条臂的厚带。
记联合密度为 \(p(C,D)\)，边缘为 \(p_C,p_D\)，
\[
       R(C,D)=\sqrt{p(C,D)},\qquad \sigma=\|R\|_{\rm op}.
\]
平方根一律逐点取。两边用各自的底测度。这里不要求 \(R\) 正定或方形。
利用 [BRIDGE](../bridge-spectrum-analysis/BRIDGE.md) 的末级噪声，在给定全部早先隐变量
\(\xi\) 后两侧独立输出，条件密度分别为 \(g_\xi,h_\xi\)。
每边对底测度积分为一。用原普通圆及实际粗化核得到 \(\xi\) 的真样本。
以下各式不需要 \(p\) 或边缘的解析值，也不需要独立生成给定一张报告的平衡场。

先独立抽 \(n\) 份 \(\xi_i\)，组成
\[
         p_n(C,D)=n^{-1}\sum_i g_{\xi_i}(C)h_{\xi_i}(D).
\]
从其右边缘抽一个 \(d\)。做法是先均匀选一根，再给它加右末层噪声。
抽出一列单位非负向量
\[
        f(C)=\sqrt{\frac{\sum_i g_{\xi_i}(C)h_{\xi_i}(d)}
                             {\sum_i h_{\xi_i}(d)}}.                  \tag{34}
\]
分母几乎处处为正。记 \(A_n=\mathbb E |f\rangle\langle f|\)，
\(\lambda_n=\|A_n\|\)。它们满足
\[
        \operatorname{Tr} A_n=1,\qquad
        \lambda_1\le\lambda_2\le\cdots \uparrow \sigma^2.             \tag{35}
\]
事实上 \(A_n=\mathbb E R_n R_n^*\)，\(R_n=\sqrt{p_n}\)。
对每个 \(C,C',D\) 用几何均值的凹性，得核逐点不超过 \(RR^*\)。
把 \(n+1\) 个样本组成的密度写成全部留一表的平均即得逐点单调性。
非负核的逐点偏序保持算子范数的次序。此处没有说差核为正半定。
大数律和概率密度积分为一给 \(p_n\to p\) 在期望 \(L^1\) 意义成立，
故 \(R_n\to R\) 在均方 Hilbert–Schmidt 范数成立，得 (35)。

还有两个变种。

* 抽到真实的 \(d\) 后从同一起点走保持 \(\xi|d\) 的核，取任意固定次数的多份
  末端或路径平均。用 \(f^2=\sum_i w_i g_{\xi_i}\)，\(w_i\) 为预定概率。
  只要 \(\mathbb E[f^2|d]=p(\cdot|d)\) 就有 \(\|\mathbb E|f\rangle\langle f|\|\le\sigma^2\)。
  这允许真实给定报告的有限步热浴，根从平衡原场加末噪声得到。
  该版本不声称步数单调或已知收敛率。
* 可换掉 \(d\) 后面的整套实现，只要每次产生单位非负 \(f\) 且保持上述条件均值。
  若用训练代理，直接拿代理替换条件密度通常不满足这个条件。

## 2　从这些列构造一个小概率矩阵

独立生成 \(r\) 列 \(f_j\)。给定这些列，从
\(\rho(c)=r^{-1}\sum_j f_j(c)^2\) 另抽 \(r\) 个独立行位置 \(c_i\)。
先均匀选列，再在该列按 \(h_{\xi_k}(d_j)\) 的比例选根 \(k\)，
最后按 \(g_{\xi_k}\) 加左侧噪声即可。**每一行共用同一位置评估全部列。**
设
\[
   M_{ij}=\frac{f_j(c_i)}{r\sqrt{\rho(c_i)}},\qquad
   Y=\lambda_{\max}(M^*M),\qquad 1/r\le Y\le1.                       \tag{36}
\]
每一行模方为 \(1/r\)，故迹严格等于一。已知末级密度时只作 \(O(nr^2)\)
次单侧密度评估，存储可逐行累计到 \(r\times r\) Gram。列内批与行抽样不可混同。

条件于列，行向量乘 \(\sqrt r\) 后是单位向量，其二矩为
\((\langle f_j,f_k\rangle/r)_{jk}\)，与 \(r^{-1}\sum_j |f_j\rangle\langle f_j|\)
有相同非零特征值。两次独立抽样先后作凸性及二矩计算，得到
\[
                \lambda_n\le\mathbb E Y\le\lambda_n+2/\sqrt r.      \tag{37}
\]
每次用到的只是单位向量外积的 Hilbert–Schmidt 范数等于一。
实用上也可直接按同一总体重复读数作均值的单侧区间，
没有把单个 \(Y\) 当作 \(\lambda_n\) 的下端。
下面把 \(\sigma^2\) 很小时这一误差收紧。

## 3　小根相对精度的计数

取 \(r\ge2,\ t>0,\ w=e^t-1\)，定义
\[
   F_{r,t}(x)=\frac{\log(1+rw)+(r-1)\log(1+wx)}{rt}.
\]
那么
\[
          \mathbb E Y\ \le\ F_{r,t'}(F_{r,t}(\lambda_n)).            \tag{38}
\]
两层用不同 \(t,t'\) 也成立。反解时对每层取
\([\,\exp((rtz-\log(1+rw))/(r-1))-1\,]_+/w\)，按外到内的次序。
对同一总体均值的严格下端可优化所有 \(t,t'\)，因没有第二次选择随机读数。
固定 \(t\) 足够小，\(F_{r,t}(x)\le (w/t)x+\log(1+rw)/(rt)\)。
若要在 \(x\asymp K^{-1}\) 辨出固定相对精度，两个有限协方差的维数
\(r=O(K\log(2K))\) 已够。这里还要另付列内的 \(n\)、真场代价、
总体均值误差以及从厚带返回原片的条件费用。

**证明。** 对任意单位向量 \(v\)，写 \(P_v=|v\rangle\langle v|\)。
固定非负有限秩 \(B\)。由指数的 Duhamel 公式，
\(q(u)=\langle v,e^{B+uP_v}v\rangle\) 满足
\[
 q'(u)=\int_0^1\langle v,e^{s(B+uP_v)}v\rangle
     \langle v,e^{(1-s)(B+uP_v)}v\rangle\,ds\le q(u).
\]
末步为谱概率律的对数凸性。积分 \(q(u)\) 得
\(\operatorname{Tr}(e^{B+tP_v}-e^B)\le w\langle v,e^Bv\rangle\)。
每一步只需在前面向量与新向量的线性张成内取迹。
若 \(v\) 是独立单位向量，二矩 \(A\) 的范数是 \(x\)，则
\(\operatorname{Tr} A e^B\le 1+x\operatorname{Tr}(e^B-I)\)。
从零开始令 \(B=t\sum_{j\le i}P_{v_j}\)，逐次条件化，
\[
 \mathbb E\operatorname{Tr}(e^{B_r}-I)
        \le w\sum_{j=0}^{r-1}(1+xw)^j\le rw(1+xw)^{r-1}.
\]
首根的指数至多为左侧迹内的量加一。用 Jensen 和
\(1+rw(1+xw)^{r-1}\le(1+rw)(1+xw)^{r-1}\) 得一次 \(F_{r,t}\)。
第二层给定列作同样论证，再用 \(F_{r,t'}\) 的凹性。这就证明 (38)。

## 4　独立检查列内误差

对 (34) 的独立批版本，用两个独立批密度 \(p_n,p'_n\)。
从二者各半混合律抽 \(y=(c,d)\)，读
\[
  Z=\frac{2\sqrt{p_n(y)p'_n(y)}}{p_n(y)+p'_n(y)},\qquad
  d_n=\mathbb E Z=\|\mathbb E R_n\|_{HS}^2,\qquad
  0\le\sigma-\sqrt{\lambda_n}\le\sqrt{1-d_n}.                       \tag{39}
\]
因为 \(\mathbb E R_n\le R\) 逐点，
\(\|R-\mathbb E R_n\|_{HS}^2\le 1-d_n\)，
且 \(A_n\succeq(\mathbb E R_n)(\mathbb E R_n)^*\)。
若底测度为概率且 \(g_\xi h_\xi\le B\)，还有
\[
  1-d_n\le\mathbb E\|R_n-R\|_{HS}^2
    \le \int_{p>0}\frac{\mathbb E(p_n-p)^2}{p}\le(B-1)/n.
\]
(37)、(38) 用于取下端时不需先有 (39) 的精度。
例如一根左端就揭示一个均匀的 \(D_0\) 元隐标记、右端完全独立时，
\(\sigma=1\)，给一列仅 \(n\) 个隐根却有
\(\lambda_n\le n/D_0\)。由置换对称首向量为常数，列的支撑至多 \(n\)，
故该例在 \(D_0\gg n\) 下必失效。这一损失与读首根所需的 \(r\) 不同。
