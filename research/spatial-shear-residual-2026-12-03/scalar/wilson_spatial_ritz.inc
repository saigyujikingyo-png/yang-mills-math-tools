    // Accumulate both time orderings of the same two normalized spatial words.
    for (int lag : {0,1,2,4,8}) {
        for (int i=0; i<2; ++i) {
            for (int j=i; j<2; ++j) {
                emit([&](int t){
                    return (central[i][t]*central[j][wrap(t+lag)]
                           +central[j][t]*central[i][wrap(t+lag)])/2;
                });
            }
        }
    }
    for (int i=0; i<2; ++i)
        emit([&](int t){return central[i][t]*(source[wrap(t+9)]-source[wrap(t-11)])/2;});
    for (int lag : {11,18})
        emit([&](int t){return -source[wrap(t-2)]*source[wrap(t+lag)];});
