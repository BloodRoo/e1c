#ifndef PROCESSBAR_H
#define PROCESSBAR_H

// 库依赖统一由 SEAL.h 提供
class ProcessBar
{
private:
  // return String time between startTime and endTime
  TString time_Cal(clock_t startTime, clock_t endTime)
  {
    clock_t time0 = endTime - startTime;
    long time = time0 / CLOCKS_PER_SEC;
    long hours = time / 3600;
    long minutes = (time - hours * 3600) / 60;
    long seconds = time - hours * 3600 - minutes * 60;
    TString Time = "";
    if (hours != 0)
    {
      Time = Time + TString::Format("%ldh ", hours);
    }
    if (minutes != 0)
    {
      Time = Time + TString::Format("%ldm ", minutes);
    }

    Time = Time + TString::Format("%lds ", seconds);
    return Time;
  }

  void process_bar(long index, long sum = 1, TString prefix = "",
                   TString suffix = "", bool endline = false)
  {
    float progress = 0.0;
    // if(index==0) cout<<endl;
    sum = entries;
    progress = index * 1.0 / sum;
    long barWidth = 70;
    std::cout << prefix;
    if (endline)
    {
      std::cout << " . . . " << suffix;
      std::cout << std::endl;
    }
    else
    {
      std::cout << "[";
      long pos = barWidth * progress;
      for (long i = 0; i < barWidth; ++i)
      {
        if (i < pos)
          std::cout << "=";
        else if (i == pos)
          std::cout << ">";
        else
          std::cout << " ";
      }
      std::cout << "] " << long(progress * 100.0) << " % " << suffix << " \r ";
      // std::cout.flush();

      if (progress == 1 || index == entries - 1)
      {
        std::cout << std::endl;
        // std::cout.flush();
      }
      else
      {
        std::cout.flush();
      }
    }
  }

public:
  long entries;
  clock_t startTime;
  long count;
  TString lasttime;
  long lastk;
  ProcessBar(long _entries) : entries(_entries)
  {
    startTime = clock();
  }

  void show(long k)
  {
    clock_t endTime = clock();
    TString usedtime = time_Cal(startTime, endTime);
    if (usedtime == lasttime)
    {
      TString lefttime =
          time_Cal(startTime,
                   (endTime - startTime) * (entries - k) / (k + 1) + startTime);
      process_bar(k, entries, " Analyzing :",
                  "Used time: " + usedtime + "Expected left time: " + lefttime +
                      "         ");
    }

    lasttime = usedtime;
  }
  void show2(long k, long step = 100)
  {
    long unit_entry = entries / step;
    if (entries < step)
    {
      unit_entry = entries;
    }
    if ((k % unit_entry == 0 && k != lastk && k != 0) || k == 100)
    {
      clock_t endTime = clock();
      TString usedtime = time_Cal(startTime, endTime);
      TString lefttime =
          time_Cal(startTime,
                   (endTime - startTime) * (entries - k) / (k + 1) + startTime);
      TString lefttimeErr =
          time_Cal(startTime,
                   (endTime - startTime) * (entries - k) / (k + 1) * sqrt(k) * 1.0 / k + startTime);
      process_bar(k, entries, " Analyzing ",
                  "Used time: " + usedtime + "Expected left time: " + lefttime +
                      " +- " + lefttimeErr + "        ",
                  true);
    }
    lastk = k;
  }
};


#endif // PROCESSBAR_H