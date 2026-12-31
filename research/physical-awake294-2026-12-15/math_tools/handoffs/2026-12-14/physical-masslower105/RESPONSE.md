# 一次原面作用差，允许符号相消

采用 [BLOCKS](BLOCKS.md) 的原表及 [LOCAL](LOCAL.md) 的非阿贝尔尺度律。这里时间固定为立方空间边长的一半，\(x=\log(u/u_0)\)。定义
\[
 D=\frac{Z(u/2;u^3)Z(3u/2;u^3)}{Z(u;u^3)^2}-1,\qquad
 X=\frac{Z(u/2;u^3)^2}{Z(u;u^3)} .
\]
各项均保留原表示的完整 Gauss 迹。\(D\) 可以在一只短圆上按 (8) 读，也可以采用三个普通配分。下列作用差不必另求真空。

固定任意 \(\theta>0\)。在 \(x\in[0,Y]\) 的原格上，将裸参数统一设成 \(B_{N,p}-c_Gx\)，保持 \(n\) 与 \(V=(2n)^3\) 不变。以 [单顶点 (9)](LOCAL.md) 的 \(L\) 记未乘裸参数的六面总价的邻域平均，写
\[
 \begin{split}
   C_{\rm raw}(x)&=c_G nV\{\mathbb E_{2n} L-\mathbb E_n L\},\\
   Q_{\rm raw}(x)&=\theta D_{\rm raw}(x)-2C_{\rm raw}(x),\\
   B_\theta(Y)&=\lim_{\rm orig}
                \sup_{0\le z\le Y}\int_0^z Q_{\rm raw}(x)\,dx .
 \end{split}                                                       \tag{53}
\]
只在这个固定长度的 \(x\) 段取原限序。若表示只有一个非零 Casimir 且无平凡子空间，\(C_{\rm raw}\) 也精确等于短圆减长圆的力平方差，见 (12)。一般表示用 (11)。这个正负顺序是必要的。

**条件定理。** 若不存在全部指定相的共同正隙，则对每个 \(\theta>0\) 必有
\[
 \boxed{\qquad
     \liminf_{Y\to\infty}
        \big[B_\theta(Y)-\log Y+\log\log Y\big]
                  \ge \log\!\left(\frac{\theta\,2^{-149}}{X(0)}\right).
       \qquad}                                                     \tag{54}
\]
所以例如任意固定的 \(\theta>0\) 上，沿一列 \(Y\to\infty\) 有
\[
         B_\theta(Y)\le \log Y-(1+\alpha)\log\log Y+O(1),
                             \qquad\alpha>0                        \tag{55}
\]
即足够推出共同正隙。这里每个前缀内保留符号，未要求局部作用差总为正，也无需额外给出热秩上端。若只方便给出非负估计，以 \(\underline{\lim}\int_0^Y (Q_{\rm raw})_+ dx\) 替代 \(B_\theta\) 仍充分。这里没有证出实际 Wilson 运行满足 (55)。

证明。逐格应用 (9) 得 \(Q_{\rm raw}=\theta D_{\rm raw}+(\log X_{\rm raw})'\)。\(D_{\rm raw}\) 和 \(\log X_{\rm raw}\) 在固定紧段联合收敛，故原函数一致收敛，(53) 的上确界可通过原限序。在实表上对 \(0\le z\le Y\) 于是有
\[
      X(z)\le X(0)\exp\left[B_\theta(Y)-\theta\int_0^z D\right].
\]
乘 \(D(z)\ge0\) 积分，得不含额外对数损失的真实上端
\[
    \int_0^Y XD\,dx\le
     \frac{X(0)e^{B_\theta(Y)}}{\theta}
                  \left(1-e^{-\theta\int_0^Y D\,dx}\right).        \tag{56}
\]
由 [BLOCKS (47)](BLOCKS.md) 逆否即为 (54)。

若 \(0<\theta<1\)，还可用 [LOCAL (13)](LOCAL.md) 的 \(w=1\) 将 \(B_\theta(Y)\) 上控为
\[
       \underline{\lim}\int_0^Y
                    \big({\cal E}_1-(1-\theta)D\big)_+dx .
\]
原格投影版或物理表的有限时间投影版同样成立。就这个**无权累计误差**而言，(55) 给出了主系数 1，而 [LOCAL (15)](LOCAL.md) 直接接单次伸盒给出的是 \(\nu/(\nu+6)\)。后者仍适用于可变权和其它加权尾部条件。差别来自 (50) 对有限区间内的共同整数作绝对误差收缩。

**逻辑边界。** 在常数 \(X>1,\ D>0\) 的尺度不变表上 \(C_2=0\)，则 \(B_\theta(Y)=\theta D Y\)。再多的有限热端下降也不能通过 (55)。同轮 [FORK](../physical-irfork105/FORK.md) 的光子极限有相同的障碍。此处只用这项表上对照来说明为何未付的部分仍是原作用的长时响应，没有把那个例子当成十月模型上的反证。
