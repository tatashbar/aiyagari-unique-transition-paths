double lowerX[97],upperX[97],s0,s1,slope;
void band(){
 ifstream in("aim2/band"); in>>s0>>s1>>slope;s0/=1000;s1/=1000;slope/=1e9;
 for(int j=0;j<=96;j++){in>>lowerX[j]>>upperX[j];assert(in);
 lowerX[j]=1+lowerX[j]/1e9-1e-9;upperX[j]=1+upperX[j]/1e9+1e-9;}
}
