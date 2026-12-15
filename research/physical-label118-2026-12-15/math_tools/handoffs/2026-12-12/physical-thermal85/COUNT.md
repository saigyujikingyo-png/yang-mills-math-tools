# 对数时长上的计数斜率与单态首窗

采用 [FROZEN](FROZEN.md) 的整数平台前提、\(k,m\) 和同一张实形状表。令
\[
 \gamma_-=\liminf_{t\to\infty}-\frac{\log e_P(t)}t,\qquad
 \gamma_+=\limsup_{t\to\infty}-\frac{\log e_P(t)}t .
\]
有 \(0<\gamma_-\le\gamma_+\le\infty\)。空间边 \(r\) 上按重数取
\[
 N_r(E)=\#\{j:E_j(r,r,r)\le E\},\qquad
 d_r(L)=\sup_{E\ge L}\frac{\log N_r(E)}{E\log r}\quad(r>1).
\]
本页的空间边属于同一张极限表，各 \(r\) 都可用原参数的辅助矩形极限定义。没有将它们的极限换成原方体同时增长时裸谱的对角线。

## 1　压力指数由低温状态数精确读出

给定任意下截点 \(L=L(r)\ge L_0>0\)，\(\log L=o(\log r)\)，则
\[
 \boxed{\quad
     \limsup_{r\to\infty}d_r(L)=3/\gamma_-,\qquad
     \liminf_{r\to\infty}d_r(L)=3/\gamma_+ . \quad}               \tag{D1}
\]
约定 \(1/\infty=0\)。上极限甚至可把能量限制到
\(L(r)\le E\le r^\epsilon\)，其中 \(\epsilon>0\) 任意固定。如果 \(\gamma_-=\gamma_+\)，该限制下的下极限也相同。各式都允许只取整数 \(r\)。

**证明。** [有限空间精度 (B5)](FROZEN.md) 给
\[
  r^3 e_P(t)-C e^{-cr}\le S_{r^3}(t)
            \le r^3 e_P(t)+\log k+C e^{-cr}
                                  \qquad(r\ge t\ge t_0).
                                                                    \tag{D2}
\]
若 \(a>3/\gamma_-\)，取 \(t=a\log r\)，则 \(S_{r^3}(t)\) 有界。由
\(\log N_r(E)\le t E+S_{r^3}(t)\)，有 \(\limsup d_r(L)\le a\)。同理给定 \(a>3/\gamma_+\)，选 \(t_i\to\infty\) 使 \(e_P(t_i)\) 的率趋近 \(\gamma_+\)，取 \(r_i\) 为 \(e^{t_i/a}\) 的最近整数，得 \(\liminf d_r(L)\le a\)。这也处理所有率为无穷的上端。

反向，若 \(0<a'<a<3/\gamma_+\)，则 \(t=a\log r\) 时所有充分大的 \(r\) 有 \(S_{r^3}(t)\ge r^\eta\) 对某个 \(\eta>0\) 成立。若 \(d_r(L)\le a'\)，按编号把 \(E\le L\) 与其余能量分开，后者对计数函数积分给
\[
 e^{S_{r^3}(t)}\le N_r(L)+t\int_L^\infty e^{-t E} N_r(E)\,dE
             \le r^{a' L}+a/(a-a').
\]
取对数至多 \(r^{o(1)}\)，矛盾。这证明下极限的下端。对 \(a<3/\gamma_-\) 选率趋近 \(\gamma_-\) 的时长 \(t_i\)，再取上述最近整数 \(r_i\)，同一证明给上极限的下端。舍入时只用 \(t_i/\log r_i\to a\)，在 \(a',a\) 之间留一固定余量即可。

最后给定 \(\epsilon>0,\ \gamma_-<\infty\)。只须将 \(a\) 取到充分接近 \(3/\gamma_-\)，另取 \(0<a_0<a\) 使 \(3-a_0\gamma_-<\epsilon/2\)。则由 (D2) 有 \(S_{r^3}(a_0\log r)\le r^{3\epsilon/4}\)。上面时长 \(t\) 中 \(E>r^\epsilon\) 的热权和至多
\[
 \exp\{r^{3\epsilon/4}-(t-a_0\log r)r^\epsilon\}=o(1).
\]
故只在截断谱上作上述分部积分，仍有同一矛盾。若 \(\gamma_-=\gamma_+\)，可在全尾这样做。若 \(\gamma_-=\infty\)，截断后的结论由上端立即成立。

## 2　单态时第一批能级的空间次数

若 \(k=1,\ m<\infty\)，有
\[
 \boxed{\quad
    3\le\liminf_{r\to\infty}\frac{\log N_r(m+\delta)}{\log r}
       \le\limsup_{r\to\infty}\frac{\log N_r(m+\delta)}{\log r}
                   \le 3(1+\delta/m) \qquad(\delta>0).\quad}       \tag{D3}
\]
所以先送 \(r\) 再送 \(\delta\downarrow0\)，两个指数都准确趋于三。这给第一批态的三维空间次数，允许固定能量窗内有任意多粒子贡献。

事实上，对任意 \(a>3/m\)，由 (D2) 无 \(\log k\) 的版本和 (B1) 得
\[
 \sum_{j>1}e^{-a(\log r) E_j(r,r,r)}
             =e^{S_{r^3}(a\log r)}-1=r^{3-am+o(1)} .
\]
另取 \(3/m<a_0<a\)。其中 \(E_j>m+\delta\) 的份额用 \(a_0\) 时长的上端，至多
\(r^{3-am-(a-a_0)\delta+o(1)}\)。其余每项至多 \(r^{-am+o(1)}\)，因为首激发的下极限为 \(m\)。这给 (D3) 的下端，上端由 (D1) 取 \(L=m+\delta\) 得出。

## 3　多态时也有固定能量范围内的计数下端

若 \(k\ge1,\ m<\infty\)，令 \(A=\log(2k)\)。对每个
\[
                E_*>\gamma_-\,[\,A e+1\,],
\]
其中 \(e=\exp(1)\)。有
\[
       \limsup_{r\to\infty}
          \frac{\log N_r(E_*)}{\log r}\ \ge\ \frac{3m}{\gamma_-}.  \tag{D4}
\]
这里的能量上端足够大，不主张在多态时也已证明 (D3)。

令 \(u=1/\gamma_-\)，取 \(b>\gamma_-\) 足够近，使 \(u E_*>A e^{b u}+1\)。存在一列 \(t_i\to\infty\) 同时满足
\[
     -t_i^{-1}\log e_P(t_i)\to\gamma_-,\qquad
           e_P(t_i-u)\le e^{bu}e_P(t_i).
\]
为证，取趋近下极限的任意很晚时长 \(T\)，考察 \(w(v)=-\log e_P(v)-bv\)。从 \(T\) 反复减 \(u\)，直到 \(w(v)\le w(v-u)\) 首次成立。在这之前 \(w\) 每次变小。因 \(w(T)=-(b-\gamma_-+o(1))T\) 而 \(w\) 在固定正紧区间有界，首次成立时 \(v\to\infty\)。由
\(w(v)\le w(T)\) 和 \(v\le T\) 有 \(\limsup -v^{-1}\log e_P(v)\le\gamma_-\)，故这些 \(v\) 合格。热压在各有限时长严格正，因为若为零，则其后恒为零，与 \(m<\infty\) 和 (B1) 矛盾。

取 \(r_i\) 为 \((A/e_P(t_i))^{1/3}\) 的最近整数，故 \(t_i/\log r_i\to3/\gamma_-\)。由 (D2)，在时长 \(t_i\) 的总真空归一热权至少 \(2k-o(1)\)，去掉最前 \(k\) 项仍至少 \(k-o(1)\)。而 \(E_j>E_*\) 的份额至多
\[
 \exp\big(S_{r_i^3}(t_i-u)-u E_*\big)
        \le k\exp(A e^{b u}-u E_*+o(1))\le k/e+o(1).
\]
所以 \(k\) 项之后且 \(E_j\le E_*\) 的热权有正的总量下端。每项至多 \(e^{-(m-o(1))t_i}\)。取对数并除以 \(\log r_i\)，即得 (D4)。这个论证只使用同一张真实形状谱表。它没有对任何原物理代理的局部谱权作正下端假设。
