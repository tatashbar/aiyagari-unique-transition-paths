#include "proposal.hpp"
using namespace std;
ofstream out("witness",ios::binary);
void receive(int id,const Proposal::Rows& rows){
 int n=rows.size();
 out.write((char*)&n,sizeof(n));out.write((char*)rows.data(),n*sizeof(rows[0]));
 cerr<<id<<" "<<n<<"\n";out.flush();
}
int main(){propose(receive);}
