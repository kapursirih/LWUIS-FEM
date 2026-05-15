classdef circle
  
  properties
    radius
  end
  
  methods
    function obj = circle(radius)
      if nargin > 0
        obj.radius=radius
      end
    end
    
    function area = calc_area(obj)
      area = pi * obj.radius^2
    end
    
    function circumf = calc_circumf(obj)
      circumf= 2 * pi * obj.radius
    end
  end
end