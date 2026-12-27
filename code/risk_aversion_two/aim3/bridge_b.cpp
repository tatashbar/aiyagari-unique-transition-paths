#include <bits/stdc++.h>
#include <cassert>
using namespace std;
#include "trial_proposal.hpp"
void receive(int,int,const vector<array<long long,3>>&);
void witness(int trial){propose(receive,trial);}
