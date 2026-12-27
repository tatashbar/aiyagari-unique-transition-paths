for n,a,b,p in [(1,924,1000,38),(2,1000,1085,35),(3,861,924,38),(4,1084,1180,32)]:
 with open('bands/'+str(n),'w') as f:
  print(a,b,p*10**6,file=f)
  for t in range(97):
   d=1800000
   print((min(0,a-1000)*10**6*93**t)//100**t-d,-((min(0,1000-b)*10**6*93**t)//100**t)+d,file=f)
