# 第 84 轮的可复核范围

## 来源和版本

十月入口固定为 [3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。[第 83 轮输入](../physical-rg83/INPUT.md)的原方体、[相投影](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean)及[本次展开的上游清单](../physical-audit84/sources.sha256)可分别复核。对本次使用的上游目录，核对脚本读到 67 个摘要及 48 处文本位置，另一组 32 个旧摘要也吻合。这是源码版本核验。论文中的条件熵、插值、几何和极限推导仍需数学审阅。

按本项目固定来源目录重新筛查了十一组公开资料及 [PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。本轮新增估计没有采用新的外部动力学假设。[分析侧对上轮的核查](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/277e64bb8c3032b20993c80502f1aefa162e17dc/research/posterior-purity-2026-12-12/AUDIT83.md)也要求按真实共同边缘取条件副本。其[原圆乘积形式](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/277e64bb8c3032b20993c80502f1aefa162e17dc/research/posterior-purity-2026-12-12/ARC.md)提供另一种较短圆检验。这里的矩形上端不以那一检验已通过为前提。

## 可以在下载目录重做的核对

运行发行根目录的 replay-all.py 会按下表顺序调用四个离线程序。各程序使用 Python 标准库或 NumPy，所用随机表有固定种子。

| 文件夹 | 检验对象 | 能发现的一类错误 |
|---|---|---|
| physical-density84 | 四态有理不等式、225 组交替弧、90 组联合条件熵、组间奇偶依赖、30 组带符号归一、八个方向积分 | 把同一份全局依赖逐次免费使用、从单段二阶量倒推谱上端 |
| physical-axis84 | 180 组原有限 Wilson 弧、54 组矩形插值、带权交换、中心平移、符号气体 | 忽略反向弧、丢掉共同端片、错误抹去拓扑失配 |
| physical-audit84 | 长标签组合、四维环和三维盒皮、真桥及对偶、逐轴时间导数、停止尺度 | 交换后误用原分母、换轴后偷偷更换耦合、在小于一步的时长调用概率核 |
| physical-codim84 | 291 张依赖图、双副本展开、192 个带符号递推、144 个带噪行列式、有限群两片互信息 | 忽略标记依赖、将条件信息的小量直接搬至无条件远片 |

若另备对应提交的十月完整仓库，可运行以下命令。变量 OCTOBER 指向含 YM 的源码根目录。

```bash
python3 -B math_tools/handoffs/2026-12-12/physical-audit84/check.py --october "$OCTOBER"
python3 -B math_tools/handoffs/2026-12-12/physical-codim84/check.py --october "$OCTOBER"
```

## 建议优先审阅的推理

1. **原格共同分母**。在 [M6、M7](../physical-axis84/MARKED.md) 中记录可以依赖更细场。记录先按真概率取值，再对共同局部资料下的两份条件律积分。拿独立历史筛相等会改变共同记录分布。把一份长圆同时用于多弧时，保留条件相对熵的整条链式等式。
2. **移动切口**。[第 (16) 式](RECTANGLE.md)把一个小段复制到旧盒的全部 \(p\) 条弧。[第 (17) 式](RECTANGLE.md)在新盒中对一个颜色的全部小段只计一次外部散度。前者按局部边缘交给旧律，后者按新参考律给壳后的条件独立求证。改变后的待测完整律无须满足这种条件独立。两步中的任一步单独使用都会让常数依赖长宽比。
3. **高能与低能**。式 (8) 的粗层随温度变化。低温只取一个固定物理尺度，允许每空间体积的热熵趋于正数。[三圆余项](../physical-audit84/SCALES.md)在物理和大盒两个尺度一同取聚点。正隙若由这个途径证明，还要控制同一对上的 \(e_P(t)-a_Q\) 沿无界时长的正指数上端，或另证[同圆下降量](../physical-audit84/DROP.md)的正指数上端。可和性仍允许任意慢的可和幂律。
4. **第 265 阶段**。[启动阈值](../physical-shape83/AXES.md)保留。这里得到的常数允许比真启动预算大很多。本轮没有通过有限体积新模拟或把另一空间几何的读数换成指定启动值。
